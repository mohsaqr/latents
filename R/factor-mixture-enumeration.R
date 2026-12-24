#' Compare factor mixture models that differ in their numbers of profiles and
#' factors and in their structure
#'
#' @description
#' `enumerate_fmm()` fits a set of factor mixture models ([fmm()]) to the same
#' continuous indicators and collects their information criteria,
#' classification quality and estimation diagnostics in one object. Each
#' candidate combines one number of profiles, one number of factors and one
#' structure. The fitted candidates stay in the result.
#'
#' A factor mixture model describes the indicators by latent profiles and by
#' continuous factors within the profiles. Choosing among candidates therefore
#' decides how much of the variation between people is treated as categorical
#' (profiles) and how much as dimensional (factors). The candidates with one
#' profile are ordinary factor analysis models, the dimensional end of that
#' choice (Clark et al., 2013).
#'
#' A lower criterion for more profiles is evidence against the model with
#' fewer, and it does not show that the profiles are distinct groups. Profiles
#' can also stand in for a factor whose distribution is skewed or otherwise
#' not normal (Bauer and Curran, 2004). Read the criteria together with the
#' classification quality, the replication of the best log likelihood, and
#' whether the profiles differ in ways that can be interpreted.
#'
#' @param data A data frame with one row per observation, holding the
#'   indicators and any columns named in `...` (such as `weights`).
#' @param vars Names of the indicator columns, all numeric. Factor mixture
#'   models of categorical, ordinal or count indicators are fitted one at a
#'   time with [fmm()].
#' @param n_profiles Numbers of profiles to fit (default `1:4`). Each number
#'   is crossed with every entry of `n_factors` and every structure in
#'   `model`. One profile gives the factor analysis model without a mixture,
#'   the baseline the mixtures are compared with.
#' @param n_factors Numbers of factors to fit (default `1`). A number gives an
#'   exploratory model, in which every indicator loads on every factor. A
#'   named list gives one confirmatory model instead: each element names the
#'   indicators of one factor, the other loadings are zero, and the factors
#'   are correlated. More factors than the indicators identify are refused:
#'   `d` indicators identify `q` exploratory factors when
#'   `(d - q)^2 >= d + q`. In an exploratory Clark model with
#'   two or more factors, the first indicators in `vars` set the scale of the
#'   factors, so put an indicator of each factor first; when they measure the
#'   same factor, the factors are nearly identical and the fit may not
#'   converge.
#' @param model The structures to fit. `NULL` (default) fits one structure,
#'   set by the switches `loadings`, `variance_model`, `intercepts` and
#'   `factor_variances` in `...` as [fmm()] sets it; with none of them, the
#'   `"CCU"` mixture of factor analysers. Otherwise, one or more of these
#'   names:
#'   * `"CCU"`, `"CUU"`, `"UCU"` and `"UUU"`, the mixtures of factor
#'     analysers of McNicholas and Murphy (2008). Each profile has its own
#'     means, and the factors describe the covariances of the indicators
#'     within it. The first letter says whether the loadings are constrained
#'     equal (`C`) across profiles or unconstrained (`U`), the second the same
#'     for the unique variances. The third, `U`, says that each indicator has
#'     its own unique variance. Choose these to describe correlated indicators
#'     within profiles with few parameters.
#'   * `"FMM-1"`, `"FMM-2E"`, `"FMM-2"`, `"FMM-3"` and `"FMM-4"`, the factor
#'     mixture models of Clark et al. (2013), in which the profiles differ in
#'     their factor means. In FMM-1 (latent class factor analysis) the factors
#'     have no variance within a profile, so the profiles are points on the
#'     factors; `q` factors then need at least `q + 1` profiles (two, when
#'     `n_factors` is a list that gives each indicator one factor), and the
#'     candidates with fewer keep their row with the reason in `error`.
#'     FMM-2 adds variance within each profile, and FMM-2E holds
#'     that variance equal across profiles. Both keep the loadings and
#'     intercepts equal across profiles, so the profiles are compared on one
#'     factor scale. FMM-3 lets the intercepts differ across profiles, and
#'     FMM-4 the intercepts and the loadings. Choose these to ask whether
#'     people differ in degree, in kind, or in both.
#'   * `"FMM-1R"`, `"FMM-2ER"`, `"FMM-2R"`, `"FMM-3R"` and `"FMM-4R"`: the
#'     same models with unique variances that differ across profiles (the
#'     plain names hold them equal).
#'
#'   [fmm()] describes each structure. Giving a switch in `...` sets one
#'   structure for every candidate, so `model` must then be left out.
#' @param ... Further arguments of [fmm()], applied to every candidate: the
#'   switches above; the search controls `n_starts`, `seed`, `max_iter`,
#'   `tol`, `min_variance`, `search`, `n_screen`, `screen_iter`,
#'   `select_start`, `boundary`, `acceleration`, `cores` and `finish`, with
#'   the defaults of [fmm()], so each candidate is searched as [fmm()]
#'   searches it, including the second pool of starts with three or more
#'   profiles; `missing` and `weights`; and the sampling design `strata`, `fpc` and `subpopulation`,
#'   which gives every candidate design-based standard errors. Other
#'   arguments of [fmm()], such as covariates, `cluster` and `rotation`, are
#'   refused; fit those models one at a time with [fmm()].
#'
#' @return An enumeration grid of class `multilpa_enumeration`, read with the
#'   accessors of [enumerate_classes()]:
#'   * [get_candidates()] (also [as.data.frame()]): one row per candidate,
#'     with its log likelihood, number of parameters, information criteria
#'     (lower is better), entropy, average posterior probabilities,
#'     convergence and the number of starts that reached its best log
#'     likelihood. [enumerate_classes()] defines every column. A candidate
#'     that could not be fitted keeps its row, with `NA` values and the
#'     reason in `error`.
#'   * [summary()]: one screen of evidence. It names the candidate with the
#'     lowest value of each criterion, and warns when every criterion is
#'     lowest at the edge of the grid (fit more profiles), when a candidate
#'     reached its best log likelihood from one start only (refit it with
#'     more starts), and when a candidate has a profile whose average
#'     posterior probability is below 0.8 (its members are classified with
#'     little certainty). It also gives the knee of BIC, the number of
#'     profiles after which BIC improves little, which needs three or more
#'     numbers of profiles.
#'   * [get_candidate()]: one candidate, an [fmm()] fit.
#'   * [plot()], [get_best()], [get_deltas()], [get_knees()] and
#'     [compare_models()], as for any grid.
#'
#'   Candidates are named by their number of profiles, as `"profiles2"`.
#'   When the grid has more than one structure or number of factors, the
#'   name adds the structure code, as `"profiles2_FMM2-1"`, which the `model`
#'   column also holds. The code is the structure's name without its hyphen,
#'   then a hyphen and the number of factors: `"CCU-1"` is the CCU mixture of
#'   factor analysers with one factor, and `"FMM2R-2"` is FMM-2R with two
#'   factors. A confirmatory model adds the positions in `vars` of each
#'   factor's indicators, factors separated by `|`, as `"FMM2-2(2,3|1,4,5)"`.
#'
#' @references
#' Bauer, D. J., & Curran, P. J. (2004). The integration of continuous and
#' discrete latent variable models: Potential problems and promising
#' opportunities. *Psychological Methods, 9*(1), 3-29.
#' \doi{10.1037/1082-989X.9.1.3}
#'
#' Clark, S. L., Muthén, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
#' R. J. (2013). Models and strategies for factor mixture analysis: An example
#' concerning the structure underlying psychological disorders. *Structural
#' Equation Modeling, 20*(4), 681-703. \doi{10.1080/10705511.2013.824786}
#'
#' McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
#' models. *Statistics and Computing, 18*(3), 285-296.
#' \doi{10.1007/s11222-008-9056-0}
#' @seealso [fmm()] to fit and describe one factor mixture model;
#'   [enumerate_lpa()] to compare latent profile models, the profile end of
#'   the choice; [bootstrap_lrt()] to test one number of profiles against the
#'   next.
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
