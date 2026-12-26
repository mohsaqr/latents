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
#' @description
#' Seven options of [lta()] change what the profiles are measured with or who
#' belongs to which group class. They cover partial measurement invariance,
#' perfect measurement, covariates of the group classes, direct effects on the
#' indicators, known classes, group classes of clusters, and logits held equal
#' across group classes. For example, a researcher studying how students move
#' across reading profiles over three semesters might allow one test item to
#' shift across occasions while keeping the other items fixed. Except for known
#' classes, the general engine of [lta()] fits all of these options.
#'
#' @section When to use it:
#' These options fit longitudinal data where individuals move between
#' unobserved profiles over time, and you want to relax the default measurement
#' or group-class structure. By default, the indicators measure the profiles in
#' the same way at every occasion, and every group class has its own initial
#' and transition logits. You use these options when your research question
#' asks whether an item drifts, when you already observe the state directly,
#' when background traits predict group membership, or when clusters share a
#' higher-level class.
#'
#' They also differ from simpler models in how much structure they impose.
#' Partial invariance lets selected indicators drift across occasions instead
#' of forcing full invariance or completely separate occasion-specific
#' parameters. Perfect measurement turns the model into a Markov chain or
#' mixture of Markov chains on observed states, while `group_covariates`,
#' `direct_effects`, `known_class`, `cluster`, and `constraints` add structured
#' predictors, observed classes, cluster-level membership, or cross-class
#' equalities.
#'
#' @section How to ask for it:
#' You turn these options on by passing them to [lta()], as in
#' `lta(..., measurement = list(occasion = c("y1", "y2")))`.
#'
#' * `measurement = list(occasion = c("y1", "y2"))`: Gives the listed
#'   indicators separate parameters at each occasion while keeping other
#'   indicators equal across occasions.
#' * `measurement = "perfect"`: Treats one indicator's categories as the
#'   profiles directly, with `n_profiles` equal to the number of categories.
#' * `group_covariates`: Models each unit's group class as a multinomial logit
#'   on unit-level covariates, or cluster-level covariates when `cluster` is
#'   supplied.
#' * `direct_effects`: Lets a covariate shift an indicator in every profile, or
#'   per profile when given as a list such as `list("y ~ z" = "varying")`.
#' * `known_class`: Supplies observed group membership for each unit instead of
#'   estimating latent group classes.
#' * `cluster`: Groups units (`id`) inside clusters so each group class
#'   describes a cluster rather than an individual unit.
#' * `constraints`: Supplies a table of logits held equal across group classes.
#'   With one group class, the table can also link probabilities.
#'
#' @section Reading the result:
#' Which output table matters depends on which option you chose. For partial
#' measurement invariance, `"profiles"` and `"responses"` give an
#' occasion-specific indicator one row per occasion with its `occasion` value,
#' and `coef()` names it `y1.occasion_2`. For perfect measurement,
#' `"responses"` shows each profile's own category with probability `1`.
#'
#' For `group_covariates`, `"group_coefficients"` stores the logits with one
#' row per design term and non-reference group class alongside Wald standard
#' errors. They are also in the `"group"` block of [parameter_inference()] and
#' in the case bootstrap. `"group_classes"` reports average class probabilities
#' weighted by `weights`. For `direct_effects`, `"direct_effects"` holds the
#' estimates and their Wald standard errors, and reported means correspond to a
#' covariate value of zero. For `known_class`, tables use `known_class` with
#' the column's values where a basic fit uses `group_class`, plus
#' `"known_classes"`.
#'
#' For `cluster`, `"group_classes"` reports class shares and expected cluster
#' counts, the group row of `"entropy"` summarizes clusters, and unit
#' `"assignments"` equal their cluster's posteriors. For `constraints`,
#' equalized logits count once in parameter counts and criteria, have one
#' standard error, and appear in `"constraints"`.
#'
#' @section Requirements:
#' An indicator listed for partial measurement invariance must appear in
#' `vars`, cannot be ordinal, count, or censored, and must be observed on at
#' least one row at every occasion. Full covariances and `direct_effects` are
#' not allowed with this option. Perfect measurement accepts only one
#' indicator, cannot use ordinal, count, or censored indicators, requires
#' `n_profiles` to equal the number of categories, and forbids full covariances
#' or `direct_effects`.
#'
#' [bootstrap_lrt()] does not take fits with partial invariance,
#' `direct_effects`, or `group_covariates` without `cluster`; use
#' [compare_models()] for these.
#'
#' Group-class covariates require at least two group classes, must be identical
#' across all rows of a unit, and cannot be constant or collinear. On a short
#' panel that cannot identify the group classes on its own, they must provide
#' enough distinct value combinations. Direct effects forbid full covariances,
#' models other than `EEI` or `VVI`, `measurement = "perfect"`, and partial
#' invariance, and their covariates cannot be constant or collinear where
#' observed.
#'
#' Known classes must be constant on each unit's rows, must each have more
#' units with an observed indicator than profiles, and cannot combine with
#' `n_group_classes` greater than `1`, `random_intercept`, or general-engine
#' options. Cluster fits must keep `cluster` constant on a unit's rows and each
#' group covariate constant on a cluster's rows, and cannot combine with
#' `mover_stayer`, `weights`, `random_intercept`, `known_class`, or continuous
#' time. Constraints cannot be used with `transitions = "occasion"`,
#' `order = 2`, or `mover_stayer`, cannot fix logits at a numeric value, cannot
#' make two group classes identical across all logits, and cannot name unknown
#' terms, profiles, or group classes, repeat a logit, or place a logit in only
#' one group class.
#'
#' @section Technical details:
#' ## Partial measurement invariance
#'
#' Use `measurement = list(occasion = c("y1", "y2"))` when you want the listed
#' indicators to have separate parameters at each occasion while the other
#' indicators keep equal parameters throughout. The invariant indicators anchor
#' the profiles, and the listed indicators may drift across occasions. Under
#' local independence, this specification equals a model with one indicator per
#' occasion observed only at its own occasion. The general engine fits it that
#' way, so expanded indicators are integrated out where they are not observed
#' regardless of what `missing` says about gaps in the data.
#'
#' The listed indicators can be continuous or categorical, and covariances must
#' be diagonal (including `model = "EEI"` or `"VVI"`). Full covariances and
#' `direct_effects` are not allowed.
#'
#' A categorical indicator keeps all its categories at every occasion; a
#' category that nobody takes at an occasion sits at its response probability
#' floor there, which is a boundary as under `measurement = "occasion"`. Model
#' comparison, refitting, and checking use the indicators as supplied, and
#' `plot(fit, what = "profiles")` draws each indicator once in one panel per
#' occasion.
#'
#' ## Perfect measurement
#'
#' Use `measurement = "perfect"` when you have one indicator that records the
#' observed state directly. Its categories, in level order, define the
#' profiles, so `n_profiles` must equal the number of categories. The model
#' becomes a Markov chain on the observed sequences, or a mixture of Markov
#' chains when `n_group_classes` is greater than `1`. It is comparable to
#' `build_mm()` and `build_mmm()` in seqHMM, `lmestMc()` in LMest, and perfect
#' states in Latent GOLD. With one group class, the estimates are the observed
#' initial and transition proportions.
#'
#' A missing state counts as a step of the chain without an observation under
#' `missing = "fiml"`. There are no measurement parameters, and `"responses"`
#' shows each profile's own category with probability `1`. Covariates,
#' second-order transitions, stayers, weights, and decoding work as in any
#' latent transition fit. When a bootstrap refit draws a resampled or simulated
#' panel that misses a state, the refit keeps the states from the original fit.
#' Under `transitions = "occasion"`, logits for leaving a state that nobody
#' occupies before that move are not identified; they are fixed at zero and not
#' counted.
#'
#' ## Group-class covariates
#'
#' Use `group_covariates` to model each unit's group class as a multinomial
#' logit on unit-level covariates:
#'
#' ```
#' P(h | w) proportional to exp(gamma_0h + w' gamma_h)
#' ```
#'
#' Group class `1` serves as the reference class, which corresponds to a
#' mixture latent Markov model with concomitant variables. The covariates are
#' read from each unit's first row and must be identical across all rows of
#' that unit. Factors expand in the same way as for `transition_covariates`.
#' With `mover_stayer = TRUE`, the stayers are one of the predicted classes.
#'
#' This option requires at least two group classes. Covariates cannot be
#' constant within the data or collinear. A covariate that separates the
#' classes sends a logit to infinity, producing a boundary fit where Wald
#' inference is not available. On a short panel (such as two occasions) that
#' cannot identify the group classes on its own, the membership model can
#' identify them if the covariates provide at least as many distinct value
#' combinations as the sum of group classes and design columns. With fewer
#' combinations the fit is refused.
#'
#' ## Direct effects
#'
#' Use `direct_effects` to let a covariate shift an indicator in every profile,
#' as under [multilpa()] (differential item functioning). For a continuous
#' indicator this shifts the mean; for a categorical indicator it shifts the
#' logits (one effect per category against the first); for an ordinal or count
#' indicator it shifts the predictor. Write a term as `"y ~ z"` or include
#' several covariates as `"y ~ z + w"`. A list such as
#' `list("y ~ z" = "varying")` gives each profile its own effect.
#'
#' The covariate is read on each row and may change over occasions. Under
#' `measurement = "occasion"`, each occasion gets its own effects.
#'
#' Direct effects cannot be combined with full covariances, with a `model`
#' other than `EEI` or `VVI`, with `measurement = "perfect"`, or with partial
#' invariance. A covariate cannot be constant where its indicator is observed,
#' and covariates for the same indicator cannot be collinear there. Under
#' `measurement = "occasion"`, a covariate also cannot be constant, and
#' covariates cannot be collinear, within the rows of one occasion.
#'
#' ## Known classes
#'
#' Supply `known_class` when group membership is observed for each unit. The
#' model is the basic one with group classes whose membership is known. A unit
#' of known class `h` has likelihood
#'
#' ```
#' P(h) sum_s P(s_1 | h) prod_t P(s_t | s_(t-1), h) prod_t f(y_t | s_t)
#' ```
#'
#' matching Mplus User's Guide example 8.13. Here `P(h)` is the observed
#' proportion. As in Mplus, the log likelihood includes the known-classes term
#' `sum_h n_h * log(n_h / n)`, and the parameters include their `H - 1` logits.
#'
#' The known class must be the same on every row of a unit, and each known
#' class must have more units with an observed indicator than profiles.
#' `known_class` cannot be combined with `n_group_classes` greater than `1`,
#' `random_intercept`, or options of the general engine. The tables of the fit
#' use `known_class` (with the column's values) where a basic fit uses
#' `group_class`, plus `"known_classes"`. Compare the fit only against fits
#' with the same known classes in [compare_models()]. [bootstrap_lrt()]
#' simulates and refits while keeping every unit's known class, and
#' [enumerate_classes()] does not accept `known_class`.
#'
#' ## Group classes of clusters
#'
#' Supply `cluster` when units (`id`) sit inside clusters and each group class
#' describes a cluster rather than an individual unit. Every unit in a cluster
#' belongs to the cluster's class, giving a two-level transition model with a
#' between-level class (Mplus `BETWEEN = cb` under `TYPE = TWOLEVEL MIXTURE`,
#' User's Guide example 10.13). A cluster of units `i` has likelihood
#' `sum_h P(h | w) prod_i L_i(h)`, where `L_i(h)` is unit `i`'s transition
#' likelihood in class `h`.
#'
#' With `cluster`, `group_covariates` describe the cluster. The cluster must be
#' the same on every row of a unit, and a group covariate must be the same on
#' every row of a cluster. Clusters of several units identify their class on a
#' panel of two occasions, so the short-panel check for group classes is waived
#' when clusters of two or more units hold more than half of all units.
#'
#' The sandwich covariance treats clusters as independent units, while BIC
#' counts units as in Mplus. With one group class, `cluster` leaves estimates
#' and likelihood unchanged and only switches the sandwich covariance to
#' clusters, serving as the null model for the number of cluster-level classes
#' in [bootstrap_lrt()] and
#' `enumerate_classes(n_group_classes = 1:3, cluster = )`. `simulate()`,
#' [monte_carlo()], and [bootstrap_lrt()] draw one class per cluster from the
#' cluster's probabilities under `group_covariates`, keeping those
#' probabilities as fitted; their `n` counts clusters with all their units.
#' [get_viterbi()] decodes a cluster's class and its units' paths together,
#' with `path_probability` at the cluster level. In
#' `compare_models(test = "lrt")`, twice the log-likelihood difference follows
#' a chi-square distribution when the cluster class carries all within-cluster
#' dependence; `"scaled_lrt"` is not available for transition models.
#'
#' [get_filtered()] and the case bootstrap do not support a fit with `cluster`.
#'
#' ## Logits held equal across group classes
#'
#' By default, every group class has its own initial and transition logits.
#' With two or more group classes, `constraints` specifies logits shared across
#' classes as a table with one row per logit or set of logits. Its columns are:
#'
#' * `parameter`: `"initial"`, `"transition"`, or `"destination"`.
#' * `equal`: A name identifying the equality set.
#' * `from`: Optional origin profile number.
#' * `to`: Optional destination profile number.
#' * `term`: Optional logit design column (`"(Intercept)"` or covariate name as
#'   in `"initial_coefficients"`).
#' * `group_class`: Optional group class number.
#'
#' Omitting a column or setting it to `NA` applies the row to all matching
#' values. A row equates each named logit across the named group classes (all
#' classes when `group_class` is omitted), and rows sharing `equal` with
#' different `group_class` values equate subsets. For example,
#' `data.frame(parameter = "transition", equal = "classes")` lets group class
#' affect only the initial state, and
#' `data.frame(parameter = c("initial", "transition"), term = "x", equal = "classes")`
#' restricts class differences on `x` while keeping intercept differences.
#'
#' A `"destination"` row gives a transition covariate one effect `g_l` on the
#' log odds of destination `l` relative to the last profile, shared across
#' origins and group classes (as in Mplus `c2 ON x` under `%OVERALL%`). Because
#' this package's logits use staying as reference, the implied effect on a move
#' from `k` to `l` is `g_l - g_k`. Equalized logits are estimated jointly,
#' count once in parameter counts and criteria, have one standard error, appear
#' in `"constraints"`, and nest inside models with fewer equalities in
#' [compare_models()]. Logits cannot be fixed at a numeric value.
#'
#' A logit table never links distinct logits; rows sharing `equal` define one
#' equality per logit across classes. With one group class, a probability
#' constraint table can link probabilities that share a name (for example,
#' `from = c(1, 2), to = c(2, 1), equal = "sym"` makes the two moves equally
#' likely). To avoid ambiguity between one-class and multi-class models, a
#' table that is complete as a probability table and has a shared name is
#' rejected when group classes are present. Such a table names one probability
#' in every row (by `to`, and for a transition by `from`) and has no `term` or
#' `group_class` column. Give each row its own name to equate those logits
#' across classes; probabilities equal to each other within a class are not
#' available with group classes. Conversely, a table with `term`,
#' `group_class`, or `"destination"` acts as a logit table for one group class
#' as well. Its equalities across classes then hold by themselves, so one table
#' serves every number of group classes.
#'
#' Constraints that make two group classes identical across all logits are
#' rejected as unidentified. Under equalities, logits for an origin that no
#' unit leaves are estimated if equated to a logit of an occupied origin;
#' otherwise they stay fixed at zero, are not counted, and are flagged
#' `estimated = FALSE`. Tables cannot name unknown terms, profiles, or group
#' classes, repeat a logit, or place a logit in only one group class.
#' `constraints` cannot be used with `transitions = "occasion"`, `order = 2`,
#' or `mover_stayer`.
#'
#' @return
#' Nothing; this page documents arguments of [lta()].
#' @seealso
#' [lta()], [get_viterbi()], [latents-conditions]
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
