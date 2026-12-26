#' Compare factor mixture models
#'
#' @description
#' `enumerate_fmm()` fits a set of factor mixture models using [fmm()] on the
#' same continuous indicators. It collects information criteria, classification
#' quality, and estimation diagnostics in one object so you can compare
#' candidates across numbers of profiles, numbers of factors, and model
#' structures. Each candidate combines one profile count, one factor
#' specification, and one structure, and the fitted models remain stored in the
#' result.
#'
#' A factor mixture model represents indicator variation through both latent
#' profiles and continuous factors within those profiles. Comparing candidates
#' helps decide how much between-person variation to treat as categorical
#' (profiles) versus dimensional (factors). A one-profile candidate reduces to
#' an ordinary factor analysis model, which provides the dimensional baseline
#' (Clark et al., 2013).
#'
#' A lower information criterion for more profiles is evidence against a model
#' with fewer profiles, not proof that the profiles are distinct groups.
#' Profiles can also approximate a factor whose distribution is skewed or
#' otherwise non-normal (Bauer & Curran, 2004). Interpret the criteria together
#' with classification quality, replication of the best log likelihood, and
#' substantive meaning.
#'
#' @details
#' ## Choosing and combining candidates
#'
#' Each candidate is fitted as [fmm()] fits it. When `model` is `NULL`,
#' supplying any of `loadings`, `variance_model`, `intercepts`, or
#' `factor_variances` in `...` applies that single structure to every
#' candidate, so `model` must be omitted.
#'
#' ## Identifiability and failed candidates
#'
#' Exploratory models other than `"FMM-1"` and `"FMM-1R"` cannot include more
#' factors than the indicators identify. For `d` indicators and `q` exploratory
#' factors, identification requires `(d - q)^2 >= d + q`, and a call that asks
#' for more factors is refused. In `"FMM-1"`, `q` factors require at least
#' `q + 1` profiles (or two profiles when `n_factors` is a named list assigning
#' each indicator to one factor). Candidates with fewer profiles, and others
#' that cannot be fitted, retain their row in the summary table with `NA`
#' values and the reason recorded in `error`.
#'
#' ## Estimation and convergence
#'
#' Each candidate runs the multi-start search from [fmm()], including `finish`
#' (which defaults to `TRUE`). Sampling-design arguments (`strata`, `fpc`,
#' `subpopulation`) produce design-based standard errors for every candidate.
#'
#' @section Structure names in model:
#' * `"CCU"`, `"CUU"`, `"UCU"`, and `"UUU"`: Mixtures of factor analysers
#'   (McNicholas & Murphy, 2008) in which each profile has its own means and
#'   factors account for within-profile indicator covariances. The first letter
#'   indicates whether loadings are constrained equal (`"C"`) or unconstrained
#'   (`"U"`) across profiles, and the second indicates the same for unique
#'   variances; the third (`"U"`) means each indicator has its own unique
#'   variance. Use these when you want parsimonious models for correlated
#'   indicators within profiles.
#' * `"FMM-1"`, `"FMM-2E"`, `"FMM-2"`, `"FMM-3"`, and `"FMM-4"`: Factor mixture
#'   models (Clark et al., 2013) whose profiles differ in factor means.
#'   `"FMM-1"` (latent class factor analysis) has no within-profile factor
#'   variance, so profiles act as points on the factors; `"FMM-2E"` holds
#'   within-profile factor variance equal across profiles, whereas `"FMM-2"`
#'   allows it to vary. Both `"FMM-2E"` and `"FMM-2"` keep loadings and
#'   intercepts equal across profiles so profiles sit on a common factor scale,
#'   `"FMM-3"` lets intercepts vary across profiles, and `"FMM-4"` lets both
#'   intercepts and loadings vary. Use these to ask whether people differ in
#'   degree, in kind, or in both.
#' * `"FMM-1R"`, `"FMM-2ER"`, `"FMM-2R"`, `"FMM-3R"`, and `"FMM-4R"`:
#'   Counterparts of the structures above whose unique variances differ across
#'   profiles rather than staying equal.
#'
#' @param data A data frame with one row per observation, holding the
#'   indicators and any columns referenced in `...` such as `weights`. It must be
#'   supplied as a data frame.
#' @param vars A character vector naming the numeric indicator columns in
#'   `data`. `enumerate_fmm()` fits continuous indicators; models for
#'   categorical, ordinal, or count indicators are fitted one at a time with
#'   [fmm()].
#' @param n_profiles One or more positive whole numbers giving the profile
#'   counts to fit; the default is `1:4`. Each value is crossed with every entry
#'   of `n_factors` and every structure in `model`. A value of `1` fits a factor
#'   analysis model without a mixture as a baseline for comparison.
#' @param n_factors One or more numbers of factors to fit, or a named list
#'   defining one confirmatory factor structure; the default is `1`. A numeric
#'   value fits an exploratory model in which every indicator loads on every
#'   factor. A named list defines one confirmatory model where each element lists
#'   the indicators for one factor, other loadings are zero, and factors are
#'   correlated. In an exploratory Clark model with two or more factors, the
#'   first indicators in `vars` set the factor scales, so place an indicator of
#'   each factor first; if they measure the same factor, the factors become
#'   nearly identical and the fit may fail to converge.
#' @param model The model structures to fit; the default is `NULL`. When
#'   `NULL`, one structure is chosen from the switches `loadings`,
#'   `variance_model`, `intercepts`, and `factor_variances` in `...` as [fmm()]
#'   sets them, or the `"CCU"` mixture of factor analysers if none are supplied.
#'   Otherwise, supply one or more structure names from the groups below. [fmm()]
#'   describes each structure.
#' @param ... Additional named arguments passed to [fmm()] for every candidate.
#'   These include the structure switches above, the search controls `n_starts`,
#'   `seed`, `max_iter`, `tol`, `min_variance`, `search`, `n_screen`,
#'   `screen_iter`, `select_start`, `boundary`, `acceleration`, `cores`, and
#'   `finish`, the missing-data and weighting options `missing` and `weights`,
#'   and the sampling-design arguments `strata`, `fpc`, and `subpopulation` for
#'   design-based standard errors. Each candidate uses the same search settings
#'   as [fmm()], including the second pool of starts when there are three or more
#'   profiles. Other arguments of [fmm()], such as covariates, `cluster`, and
#'   `rotation`, are refused; fit those models one at a time with [fmm()].
#' @return
#' An enumeration grid, inspected with the accessors from
#' [enumerate_classes()]:
#'
#' * [get_candidates()] (and `as.data.frame()`): Returns one row per candidate
#'   with log likelihood, parameter count, information criteria (lower is
#'   better), entropy, average posterior probabilities, convergence status, and
#'   the number of starts that reached the best log likelihood. Unfitted
#'   candidates keep their row with `NA` metrics and the reason in `error`.
#'   [enumerate_classes()] defines every column.
#' * `summary()`: Prints a screen of evidence naming the lowest-scoring
#'   candidate per criterion and the BIC knee (the profile count after which
#'   BIC improves little, requiring at least three profile counts). It also
#'   warns when every criterion is lowest at the edge of the grid (fit more
#'   profiles), when a candidate reached its best log likelihood from one start
#'   only (refit it with more starts), and when a candidate has a profile whose
#'   average posterior probability is below `0.8` (its members are classified
#'   with little certainty).
#' * [get_candidate()]: Returns one candidate as an [fmm()] fit.
#' * `plot()`, [get_best()], [get_deltas()], [get_knees()], and
#'   [compare_models()]: Work as on other enumeration grids.
#'
#' Candidate names use `"profiles2"` when only profile counts vary. When
#' multiple structures or factor counts are included, names append the
#' structure code, such as `"profiles2_FMM2-1"` (also stored in `model`).
#' Structure codes remove the hyphen from the structure name and append a
#' hyphen and the factor count (for example, `"CCU-1"` is the CCU mixture with
#' one factor, and `"FMM2R-2"` is FMM-2R with two factors). Confirmatory models
#' append indicator positions in `vars` grouped by `|`, such as
#' `"FMM2-2(2,3|1,4,5)"`.
#' @references
#' Bauer, D. J., & Curran, P. J. (2004). The integration of continuous and
#' discrete latent variable models: Potential problems and promising
#' opportunities. _Psychological Methods, 9_(1), 3-29.
#' \doi{10.1037/1082-989X.9.1.3}
#'
#' Clark, S. L., Muth\enc{é}{e}n, B., Kaprio, J., D'Onofrio, B. M., Viken, R.,
#' & Rose, R. J. (2013). Models and strategies for factor mixture analysis: An
#' example concerning the structure underlying psychological disorders.
#' _Structural Equation Modeling, 20_(4), 681-703.
#' \doi{10.1080/10705511.2013.824786}
#'
#' McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
#' models. _Statistics and Computing, 18_(3), 285-296.
#' \doi{10.1007/s11222-008-9056-0}
#' @seealso
#' [fmm()] to fit and describe one factor mixture model; [enumerate_lpa()] to
#' compare latent profile models, the profile end of the choice;
#' [bootstrap_lrt()] to test one number of profiles against the next.
#' @examples
#' # Mixtures of factor analysers with one to three profiles (the default
#' # structure, CCU) for five self-regulated learning scores. Two starts per
#' # candidate keep the example fast; an analysis needs more.
#' scores <- c("cognitive_strategies", "intrinsic_value", "self_efficacy",
#'             "self_regulation", "test_anxiety")
#' models <- enumerate_fmm(srl, scores, n_profiles = 1:3, n_starts = 2, seed = 1)
#' summary(models)
#'
#' # One candidate, as an fmm() fit:
#' get_candidate(models, "profiles2")
#' @export
enumerate_fmm <- function(data, vars, n_profiles = 1:4, n_factors = 1, model = NULL,
                          ...) {
  .latents_require(
    "`enumerate_fmm()` needs `data`, the data frame of the observations" = !missing(data),
    "`enumerate_fmm()` needs `vars`, the names of the indicator columns" = !missing(vars))
  data_expression <- substitute(data)
  .latents_check_data_frame(data, data_expression)
  .latents_require(
    "`vars` must be a character vector of column names" =
      is.character(vars) && length(vars) >= 1L && !anyNA(vars),
    "Every column in `vars` must be in `data`" = all(vars %in% names(data)),
    "`vars` must name numeric columns: fmm() fits continuous indicators" =
      all(vapply(data[vars], is.numeric, logical(1))),
    "`n_profiles` must be one or more positive whole numbers" =
      is.numeric(n_profiles) && length(n_profiles) > 0L &&
      all(is.finite(n_profiles)) && all(n_profiles >= 1) &&
      all(n_profiles == floor(n_profiles)))
  extra <- list(...)
  if (length(extra) > 0L && (is.null(names(extra)) || any(!nzchar(names(extra))))) {
    stop(errorCondition("Every argument in `...` must be named.",
                        class = "latents_bad_argument", call = NULL))
  }
  switch_names <- c("loadings", "variance_model", "intercepts", "factor_variances")
  # The sampling design of the candidates (`strata`, `fpc`, `subpopulation`)
  # is that of enumerate_classes(), which fits them.
  refused <- setdiff(names(extra), c(switch_names, .latents_factor_controls(), "finish",
                                     "strata", "fpc", "subpopulation"))
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(
      "`enumerate_fmm()` does not take %s; it takes the switches and controls of fmm().",
      paste(sprintf("`%s`", refused), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  given <- intersect(names(extra), switch_names)
  if (!is.null(model) && length(given) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`model` and %s both set the factor structure; name the structures",
      "with `model` alone."), paste(sprintf("`%s`", given), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  switch_sets <- if (is.null(model)) list(extra[given]) else .latents_fmm_models(model)
  # A count, several counts, or one pattern.
  factor_sets <- if (is.list(n_factors)) list(n_factors) else {
    .latents_require("`n_factors` must be numbers of factors or one named list" =
                       is.numeric(n_factors) && length(n_factors) > 0L)
    as.list(unique(n_factors))
  }
  defaults <- lapply(.latents_fmm_switch_choices(), `[[`, 1L)
  structures <- unlist(lapply(factor_sets, function(factors) {
    lapply(switch_sets, function(switches) {
      switches <- utils::modifyList(defaults, switches)
      switches <- stats::setNames(lapply(switch_names, function(name) {
        .latents_match_arg(switches[[name]], .latents_fmm_switch_choices()[[name]], name)
      }), switch_names)
      # A latent class factor analysis with too few profiles is refused
      # where each candidate is fitted, and keeps its row: checked here with
      # the largest number of profiles, one such candidate stopped the grid.
      c(.latents_fmm_structure(data, vars, max(n_profiles), factors, switches,
                               check_profiles = FALSE),
        list(switches = switches, n_factors = list(factors)))
    })
  }), recursive = FALSE)
  lapply(structures, function(structure) .latents_check_uncorrelated(
    structure$switches$factor_variances, structure$n_factors[[1L]],
    structure$switches$intercepts))
  codes <- vapply(structures, `[[`, character(1), "structure")
  controls <- extra[setdiff(names(extra), switch_names)]
  # `finish` is fmm()'s own control (R/factor-mixture-finish.R): the profile
  # engine takes it under another name.
  finish <- if ("finish" %in% names(controls)) controls[["finish"]] else TRUE
  if (!isTRUE(finish) && !isFALSE(finish)) {
    stop(errorCondition("`finish` must be TRUE or FALSE.",
                        class = "latents_bad_argument", call = NULL))
  }
  engine_controls <- c(controls[setdiff(names(controls), "finish")],
                       if (isFALSE(finish)) list(.factor_finish = FALSE))
  # Each candidate is fitted as fmm() fits it: enumerate_classes() gives a
  # factor structure the search fmm() makes when none is given
  # (`.multilpa_enumeration_arguments()`).
  grid <- .multilpa_quiet_single_level(do.call(enumerate_classes, c(
    list(data = data, vars = vars, id = NULL, n_profiles = n_profiles,
         model = unique(codes)), engine_controls)))
  # Each candidate is an fmm() fit: its factors named, its call fmm()'s.
  table <- .subset2(grid, "table")
  grid$fits <- stats::setNames(lapply(seq_along(grid$fits), function(i) {
    fit <- grid$fits[[i]]
    if (is.null(fit)) return(fit)
    structure <- structures[[match(table$model[i], codes)]]
    fit <- .latents_fmm_label(fit, structure$names)
    # Read by the refits of the bootstrap, bootstrap_lrt() and sensitivity().
    if (isFALSE(finish)) fit$factor_finish <- FALSE
    .latents_warn_unspanned_factors(fit)
    fit$call <- as.call(c(list(as.name("fmm"), data = data_expression, vars = vars,
                               n_profiles = table$n_profiles[i],
                               n_factors = structure$n_factors[[1L]]),
                          structure$switches, controls))
    fit
  }), names(grid$fits))
  grid$call <- match.call()
  grid
}

#' The choices of each switch of fmm(), its default first
#' @return A named list of character vectors.
#' @noRd
.latents_fmm_switch_choices <- function() {
  list(loadings = c("equal", "varying"), variance_model = c("equal", "varying"),
       intercepts = c("varying", "equal"),
       factor_variances = c("equal", "varying", "zero", "uncorrelated"))
}

#' The switches of each named factor mixture model
#' @param model Names from `enumerate_fmm()`'s `model`.
#' @return A list of switch lists, one per distinct name.
#' @noRd
.latents_fmm_models <- function(model) {
  mfa <- list(CCU = list(loadings = "equal", variance_model = "equal"),
              CUU = list(loadings = "equal", variance_model = "varying"),
              UCU = list(loadings = "varying", variance_model = "equal"),
              UUU = list(loadings = "varying", variance_model = "varying"))
  # The switches of each Clark model, from its row of .latents_clark_models().
  models <- .latents_clark_models()
  clark <- stats::setNames(lapply(seq_len(nrow(models)), function(row) {
    list(intercepts = if (models$intercepts_shared[row]) "equal" else "varying",
         loadings = if (models$loadings_shared[row]) "equal" else "varying",
         factor_variances = models$factor_variances[row])
  }), paste0("FMM-", models$model))
  known <- c(mfa, clark,
             stats::setNames(lapply(clark, c, list(variance_model = "varying")),
                             paste0(names(clark), "R")))
  .latents_require("`model` must be NULL or a character vector of names" =
                     is.character(model) && length(model) > 0L && !anyNA(model))
  unknown <- setdiff(model, names(known))
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf(
      "`model` names %s, which is not a factor mixture model. Use %s.",
      paste(sprintf("`%s`", unknown), collapse = ", "),
      paste(sprintf("\"%s\"", names(known)), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  known[unique(model)]
}
