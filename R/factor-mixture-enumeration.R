#' Fit factor mixture models with different numbers of profiles and factor
#' structures, and compare them
#'
#' @description
#' `enumerate_fmm()` fits factor mixture models ([fmm()]) with different
#' numbers of profiles, numbers of factors and factor structures. It brings
#' together evidence about fit, classification, and estimation stability to
#' support the choice among them, as [enumerate_lpa()] does for latent profile
#' models. Each fitted candidate remains available for detailed examination.
#'
#' @details
#' Every number of profiles is crossed with every entry of `n_factors` and
#' every structure in `model`; each combination is one candidate, fitted as
#' [fmm()] fits it. The grid is an [enumerate_classes()] grid, so
#' [get_candidates()], [get_best()], [get_candidate()], [summary()],
#' [plot()], [compare_models()] and `get_results(grid, "lmr")` read it as they
#' read a grid of latent profile models.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the continuous indicator columns.
#' @param n_profiles Numbers of profiles to compare, specified as positive
#'   integers. Default `1:4`.
#' @param n_factors The factor structures: one or more numbers of factors
#'   (exploratory models, as in [fmm()]), or one named list of the
#'   indicators of each factor (a confirmatory model). Default `1`.
#' @param model `NULL` (default), the structure the switches in `...` set
#'   (as in [fmm()]: equal loadings and unique variances when none is given);
#'   or the structures to cross, by name:
#'   * `"CCU"`, `"CUU"`, `"UCU"`, `"UUU"`: mixtures of factor analysers
#'     (McNicholas and Murphy, 2008), the first letter for the loadings and
#'     the second for the unique variances, constrained equal (`C`) or
#'     unconstrained (`U`) across profiles;
#'   * `"FMM-1"` to `"FMM-4"`: the factor mixture models of Clark et al.
#'     (2013), and `"FMM-2E"`, their FMM-2 with factor covariances equal
#'     across profiles, all with equal unique variances; `"FMM-1R"`,
#'     `"FMM-2ER"`, `"FMM-2R"`, `"FMM-3R"` and `"FMM-4R"` the same with
#'     unique variances varying across profiles. [fmm()] describes them.
#'
#'   Giving `loadings`, `variance_model`, `intercepts` or `factor_variances`
#'   in `...` sets one structure for every candidate; `model` must then be
#'   left out.
#' @param ... Further arguments for [fmm()], used for every candidate: the
#'   switches above, or the controls `n_starts`, `seed`, `max_iter`, `tol`,
#'   `min_variance`, `missing`, `weights`, `search`, `n_screen`,
#'   `screen_iter`, `select_start`, `boundary`, `acceleration` and `cores`;
#'   and the sampling design `strata`, `fpc` and `subpopulation`, which every
#'   candidate then carries (its estimates from the rows of the
#'   subpopulation, its standard errors design-based).
#' @return An object of class `multilpa_enumeration`, as [enumerate_classes()]
#'   returns. [get_candidates()] (also [as.data.frame()]) gives one row per
#'   candidate with its log likelihood, information criteria, entropy,
#'   convergence and replication, the `model` column naming its structure
#'   code (such as `"CCU-1"`, or `"FMM2-2"` for two factors); [get_best()]
#'   and [summary()] the candidate with the lowest value of each criterion;
#'   [plot()] the criteria against the number of profiles; and
#'   [get_candidate()] one fitted candidate, an [fmm()] fit. A candidate that
#'   could not be fitted keeps its row, with `NA` values.
#' @section Conditions:
#'   `latents_bad_argument` for an unknown name in `model`, for `model`
#'   together with a switch in `...`, for an argument [fmm()] does not take,
#'   and for a switch combination that defines no model;
#'   `latents_unidentified` for more factors than the indicators identify or
#'   a pattern that identifies none; a `latents_collinear_references` warning
#'   as in [fmm()]. A `latents_single_start` message names the candidates
#'   whose best log likelihood was reached from one start only.
#' @references
#' Clark, S. L., Muthén, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
#' R. J. (2013). Models and strategies for factor mixture analysis: An example
#' concerning the structure underlying psychological disorders. *Structural
#' Equation Modeling, 20*(4), 681-703. \doi{10.1080/10705511.2013.824786}
#'
#' McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
#' models. *Statistics and Computing, 18*(3), 285-296.
#' \doi{10.1007/s11222-008-9056-0}
#' @seealso [fmm()] to fit one model; [enumerate_lpa()] for latent profile
#'   models; [bootstrap_lrt()] to test one number of profiles against another.
#' @examples
#' models <- enumerate_fmm(srl, c("cognitive_strategies", "intrinsic_value",
#'                                "self_efficacy", "self_regulation",
#'                                "test_anxiety"),
#'                         n_profiles = 1:2, model = c("CCU", "FMM-2"),
#'                         n_starts = 2, seed = 1)
#' summary(models)
#' @export
enumerate_fmm <- function(data, vars, n_profiles = 1:4, n_factors = 1, model = NULL,
                          ...) {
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
  refused <- setdiff(names(extra), c(switch_names, .latents_factor_controls(),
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
      c(.latents_fmm_structure(data, vars, max(n_profiles), factors, switches),
        list(switches = switches, n_factors = list(factors)))
    })
  }), recursive = FALSE)
  codes <- vapply(structures, `[[`, character(1), "structure")
  controls <- extra[setdiff(names(extra), switch_names)]
  grid <- .multilpa_quiet_single_level(do.call(enumerate_classes, c(
    list(data = data, vars = vars, id = NULL, n_profiles = n_profiles,
         model = unique(codes)), controls)))
  # Each candidate is an fmm() fit: its factors named, its call fmm()'s.
  table <- .subset2(grid, "table")
  grid$fits <- stats::setNames(lapply(seq_along(grid$fits), function(i) {
    fit <- grid$fits[[i]]
    if (is.null(fit)) return(fit)
    structure <- structures[[match(table$model[i], codes)]]
    fit <- .latents_fmm_label(fit, structure$names)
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
       factor_variances = c("equal", "varying", "zero"))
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
