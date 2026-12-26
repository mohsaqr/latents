# Mixture regression with several outcomes (multivariate outcomes; with
# repeated measures, parallel-process or multi-trajectory mixtures).
#
# One latent class variable, J outcomes. Outcome j has its own formula,
# family and class-specific or class-invariant coefficients, and given the
# class the outcomes are independent:
#
#   L = prod_u sum_k pi_uk prod_j prod_{i in u} f_jk(y_ij),
#
# with u a unit (a row of the data, or under class_level = "group" the rows
# of one `id`), pi_uk a multinomial logit of the membership covariates and
# f_jk the density of outcome j under the regression of class k. A row
# missing outcome j is simply absent from that outcome's product.
#
# The Gaussian outcomes may be tied beyond conditional independence, by a
# residual covariance between outcomes measured on the same row and by random
# effects of each outcome's own design, which may covary between outcomes:
# they then form the multivariate normal block of R/growth-multitrajectory.R.
#
# Estimation. EM under conditional independence, with the M-steps of the
# single-outcome engine applied outcome by outcome; a model with a Gaussian
# block is then finished by quasi-Newton (L-BFGS-B) on the full likelihood
# with its analytic gradient. Scores are analytic (Fisher's identity) and the
# observed information is the numerical Jacobian of the total score.
#
# References: Wedel, M., & DeSarbo, W. S. (1995). A mixture likelihood
# approach for generalized linear models. Journal of Classification, 12,
# 21-55. Gruen, B., & Leisch, F. (2008). FlexMix version 2: finite mixtures
# with concomitant variables and varying and constant parameters. Journal of
# Statistical Software, 28(4), 1-35. Nagin, D. S., Jones, B. L., Passos,
# V. L., & Tremblay, R. E. (2018). Group-based multi-trajectory modeling.
# Statistical Methods in Medical Research, 27, 2015-2023. Vermunt, J. K., &
# Magidson, J. (2016). Technical guide for Latent GOLD 5.1. Statistical
# Innovations.

#' Is `formula` a list of formulas, one per outcome?
#' @param formula The `formula` argument of `mixture_regression()`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.mvr_is_multivariate <- function(formula) {
  is.list(formula) && !inherits(formula, "formula")
}

#' Refuse the several-outcome arguments in a single-outcome call
#' @param residual_covariance,random_cross_covariance As given.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.mvr_single_outcome_only <- function(residual_covariance, random_cross_covariance) {
  residual_covariance <- .latents_match_arg(residual_covariance,
                                            c("none", "equal", "varying"),
                                            "residual_covariance")
  if (!identical(residual_covariance, "none") || !isFALSE(random_cross_covariance)) {
    stop(errorCondition(paste(
      "`residual_covariance` and `random_cross_covariance` relate several outcomes",
      "to one another; give `formula` as a list of formulas, one per outcome."),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' Check the names of a per-outcome argument
#'
#' Names are all given or none. Given, each is an outcome, once; so a value
#' can never land on another outcome than the one it names.
#' @param value The argument as given (a vector or a list).
#' @param argument The argument's name.
#' @param outcomes The outcomes' names.
#' @return Whether `value` is named; raises `latents_bad_argument`.
#' @noRd
.mvr_named <- function(value, argument, outcomes) {
  given <- names(value)
  if (is.null(given) || all(!nzchar(given))) return(FALSE)
  problem <- if (any(!nzchar(given) | is.na(given))) {
    "some of its elements are named and some are not"
  } else if (anyDuplicated(given) > 0L) {
    sprintf("it names %s more than once",
            paste(sprintf("`%s`", unique(given[duplicated(given)])), collapse = ", "))
  } else if (!all(given %in% outcomes)) {
    sprintf("%s %s no outcome", paste(sprintf("`%s`", setdiff(given, outcomes)),
                                      collapse = ", "),
            if (length(setdiff(given, outcomes)) > 1L) "are" else "is")
  }
  if (!is.null(problem)) {
    stop(errorCondition(sprintf(paste(
      "`%s` must be named by the outcomes it applies to (%s), each once, or not",
      "named at all: %s."), argument, paste(outcomes, collapse = ", "), problem),
      class = "latents_bad_argument", call = NULL))
  }
  TRUE
}

#' One value per outcome of an argument that takes one or one per outcome
#'
#' Unnamed: one value for every outcome, or one per outcome in order. Named
#' by outcome: the named outcomes take their value and the others the
#' default.
#' @param value The argument as given, or `NULL` for its default.
#' @param choices The accepted values; the first is the default.
#' @param argument The argument's name.
#' @param outcomes The outcomes' names.
#' @return A character vector named by outcome, with attribute `"broadcast"`:
#'   whether one unnamed value (or the default) stands for every outcome.
#' @noRd
.mvr_per_outcome <- function(value, choices, argument, outcomes) {
  n <- length(outcomes)
  default <- stats::setNames(rep(choices[[1L]], n), outcomes)
  if (is.null(value)) return(structure(default, broadcast = TRUE))
  if (!is.character(value) || length(value) == 0L) {
    stop(errorCondition(sprintf(paste(
      "`%s` must be one value, for every outcome, or one per outcome (%d)."),
      argument, n), class = "latents_bad_argument", call = NULL))
  }
  named <- .mvr_named(value, argument, outcomes)
  if (!named && !length(value) %in% c(1L, n)) {
    stop(errorCondition(sprintf(paste(
      "`%s` must be one value, for every outcome, or one per outcome (%d)."),
      argument, n), class = "latents_bad_argument", call = NULL))
  }
  matched <- vapply(unname(value), function(one) .latents_match_arg(one, choices, argument),
                    character(1))
  if (named) {
    default[names(value)] <- matched
    return(structure(default, broadcast = FALSE))
  }
  structure(stats::setNames(rep_len(matched, n), outcomes), broadcast = length(value) == 1L)
}

#' One formula per outcome of an argument that takes names, a formula or a
#' list of either
#' @param value `NULL`, names, a one-sided formula, or a list with one of
#'   those (or `NULL`) per outcome: unnamed and in order, or named by the
#'   outcomes it applies to.
#' @param argument The argument's name.
#' @param outcomes The outcomes' names.
#' @return A list of `NULL` or one-sided formulas, named by outcome.
#' @noRd
.mvr_formula_per_outcome <- function(value, argument, outcomes) {
  n <- length(outcomes)
  if (!is.list(value) || inherits(value, "formula")) {
    return(stats::setNames(rep(list(.mixture_as_formula(value, argument)), n), outcomes))
  }
  named <- .mvr_named(value, argument, outcomes)
  if (!named && length(value) != n) {
    stop(errorCondition(sprintf(paste(
      "A list `%s` must have one element per outcome (%d), or be named by the",
      "outcomes it applies to: %s."), argument, n, paste(outcomes, collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  if (!named) names(value) <- outcomes
  stats::setNames(lapply(outcomes, function(outcome) {
    .mixture_as_formula(value[[outcome]], argument)
  }), outcomes)
}

#' Fit a mixture regression with several outcomes
#'
#' The several-outcome branch of `mixture_regression()`: resolves the
#' arguments per outcome, refuses what the joint model does not cover, builds
#' the specification, runs the starts and attaches the inference.
#'
#' @param args The evaluated arguments of `mixture_regression()`.
#' @param given The names of the arguments the caller gave.
#' @param call The call, stored with the fit.
#' @return A `latents_multivariate_regression` fit.
#' @noRd
.mvr_mixture_regression <- function(args, given, call) {
  bad_argument <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if_given <- function(name) if (name %in% given) args[[name]]
  formulas <- args$formula
  # A `Surv()` outcome makes the joint model of a trajectory and a time to an
  # event (R/joint-survival.R).
  if (.jsurv_is_joint(formulas)) return(.jsurv_mixture_regression(args, given, call))
  two_sided <- vapply(formulas, function(one) {
    inherits(one, "formula") && length(one) == 3L
  }, logical(1))
  .latents_require(
    "A list `formula` must hold two-sided formulas, one per outcome" =
      length(formulas) >= 1L && all(two_sided),
    "`data` must be a data frame" = is.data.frame(args$data),
    "`n_classes` must be a single positive integer, or one per outcome" =
      is.numeric(args$n_classes) && length(args$n_classes) >= 1L &&
        all(vapply(args$n_classes, .mixture_is_count, logical(1))),
    "`id` must be NULL or a single column name" =
      is.null(args$id) || (is.character(args$id) && length(args$id) == 1L &&
                             !is.na(args$id)),
    "`n_starts` must be a single non-negative integer" =
      is.numeric(args$n_starts) && length(args$n_starts) == 1L &&
      is.finite(args$n_starts) && args$n_starts >= 0 &&
      args$n_starts == floor(args$n_starts),
    "`max_iter` must be a single non-negative integer" =
      is.numeric(args$max_iter) && length(args$max_iter) == 1L &&
      is.finite(args$max_iter) && args$max_iter >= 0 &&
      args$max_iter == floor(args$max_iter),
    "`tol` must be a single positive number" =
      is.numeric(args$tol) && length(args$tol) == 1L && is.finite(args$tol) &&
      args$tol > 0,
    "`min_variance` must be a single positive number" =
      is.numeric(args$min_variance) && length(args$min_variance) == 1L &&
      is.finite(args$min_variance) && args$min_variance > 0,
    "`seed` must be NULL or a single number" =
      is.null(args$seed) || (is.numeric(args$seed) && length(args$seed) == 1L),
    "`random_diagonal` must be TRUE or FALSE" =
      isTRUE(args$random_diagonal) || isFALSE(args$random_diagonal),
    "`random_cross_covariance` must be TRUE or FALSE" =
      isTRUE(args$random_cross_covariance) || isFALSE(args$random_cross_covariance)
  )
  .multilpa_check_seed(args$seed)
  outcomes <- names(formulas) %||% rep("", length(formulas))
  responses <- vapply(formulas, function(one) deparse1(one[[2L]]), character(1))
  outcomes[!nzchar(outcomes)] <- responses[!nzchar(outcomes)]
  if (anyDuplicated(outcomes) > 0L || any(grepl("[.:~]", outcomes))) {
    bad_argument(paste(
      "The outcomes need distinct names without `.`, `:` or `~`: name the",
      "formulas of the list, as in `list(maths = y1 ~ time, reading = y2 ~ time)`."))
  }
  names(formulas) <- outcomes
  # What the joint model does not cover is refused, not ignored.
  unsupported <- c(
    if (args$n_group_classes != 1L) "`n_group_classes`",
    if (length(all.vars(.mixture_as_formula(args$group_membership,
                                             "group_membership"))) > 0L)
      "`group_membership`",
    if (!is.null(args$cluster)) "`cluster`",
    if (!is.null(args$known_class)) "`known_class`",
    if (!is.null(args$constraints)) "`constraints`",
    if (!is.null(args$integration_points)) "`integration_points`",
    if (!isFALSE(args$random_membership)) "`random_membership`",
    if ("residual_correlation" %in% given &&
        !identical(args$residual_correlation, "none")) "`residual_correlation`",
    if (!is.null(args$residual_time) &&
        !any(if_given("variance") %in% c("occasion", "occasion_by_class")))
      "`residual_time`",
    if ("invariance" %in% given) "`invariance`",
    if ("defaults" %in% given && !identical(args$defaults, "latents")) "`defaults`")
  if (length(unsupported) > 0L) {
    bad_argument(sprintf(paste(
      "A mixture regression with several outcomes does not take %s; fit the",
      "outcomes one at a time for those models."), paste(unsupported, collapse = ", ")))
  }
  if (!is.null(args$weights)) {
    .latents_refuse_weights("a mixture regression with several outcomes")
  }
  # EM runs unaccelerated here (the quasi-Newton finish takes its place): an
  # acceleration that was asked for is refused, not dropped.
  if ("acceleration" %in% given &&
      !identical(.latents_match_arg(args$acceleration, c("squarem", "none"),
                                    "acceleration"), "none")) {
    bad_argument(paste(
      "A mixture regression with several outcomes runs EM without acceleration",
      "and finishes by quasi-Newton: leave `acceleration` out, or give \"none\"."))
  }
  family_choices <- c("gaussian", "binomial", "poisson", "negative_binomial",
                      "zero_inflated_poisson", "zero_inflated_negative_binomial",
                      "ordinal", "censored_normal", "nominal", "beta")
  family <- .mvr_per_outcome(if_given("family"), family_choices, "family", outcomes)
  variance <- .mvr_per_outcome(if_given("variance"),
                               c("varying", "equal", "occasion", "occasion_by_class"),
                               "variance", outcomes)
  thresholds <- .mvr_per_outcome(if_given("thresholds"), c("varying", "equal"),
                                 "thresholds", outcomes)
  inflation <- .mvr_per_outcome(if_given("inflation"), c("varying", "equal"),
                                "inflation", outcomes)
  censoring <- .mvr_per_outcome(if_given("censoring"), c("below", "above", "both"),
                                "censoring", outcomes)
  link <- .mvr_per_outcome(if_given("link"), c("logit", "probit"), "link", outcomes)
  common <- .mvr_formula_per_outcome(args$common, "common", outcomes)
  random <- .mvr_formula_per_outcome(args$random, "random", outcomes)
  inflation_covariates <- .mvr_formula_per_outcome(args$inflation_covariates,
                                                   "inflation_covariates", outcomes)
  # An argument of one family, given once, applies to the outcomes of that
  # family; given per outcome it must be the default elsewhere.
  for_family <- function(values, applies, argument, needs) {
    default <- values
    default[] <- eval(formals(mixture_regression)[[argument]])[[1L]]
    # Given once it needs an outcome to apply to.
    nowhere <- isTRUE(attr(values, "broadcast")) && !any(applies) && any(values != default)
    if (isTRUE(attr(values, "broadcast")) && !nowhere) values[!applies] <- default[!applies]
    misplaced <- !applies & values != default
    if (any(misplaced)) {
      bad_argument(sprintf(
        "`%s = \"%s\"` is given for %s, but it applies to %s outcomes only.", argument,
        values[misplaced][[1L]], paste(names(values)[misplaced], collapse = ", "), needs))
    }
    stats::setNames(as.vector(values), names(values))
  }
  normal <- family %in% c("gaussian", "censored_normal")
  dispersed <- normal | family %in% c("negative_binomial",
                                      "zero_inflated_negative_binomial", "beta")
  zero_inflated <- family %in% c("zero_inflated_poisson",
                                 "zero_inflated_negative_binomial")
  variance <- for_family(variance, dispersed, "variance",
                         "Gaussian, censored-normal, negative-binomial and beta")
  thresholds <- for_family(thresholds, family == "ordinal", "thresholds", "ordinal")
  inflation <- for_family(inflation, zero_inflated, "inflation", "zero-inflated")
  censoring <- for_family(censoring, family == "censored_normal", "censoring",
                          "censored-normal")
  link <- for_family(link, family %in% c("binomial", "ordinal"), "link",
                     "binomial and ordinal")
  family <- stats::setNames(as.vector(family), outcomes)
  # Given once, `inflation_covariates` and `random` apply to the outcomes
  # that can have them: the zero-inflated ones, the Gaussian ones.
  once <- function(value) !is.null(value) && (!is.list(value) || inherits(value, "formula"))
  if (once(args$inflation_covariates)) {
    if (!any(zero_inflated)) {
      bad_argument("`inflation_covariates` needs a zero-inflated outcome.")
    }
    inflation_covariates[!zero_inflated] <- list(NULL)
  }
  if (once(args$random)) {
    if (!any(family == "gaussian")) {
      bad_argument(paste("With several outcomes, random effects (`random`) are",
                         "available for Gaussian outcomes, and there is none."))
    }
    random[family != "gaussian"] <- list(NULL)
  }
  class_level <- .latents_match_arg(args$class_level, c("observation", "group"),
                                    "class_level")
  missing <- .latents_match_arg(args$missing, c("error", "omit"), "missing")
  select_start <- .latents_match_arg(args$select_start, c("likelihood", "converged"),
                                     "select_start")
  vcov_type <- .latents_match_arg(args$vcov_type, c("observed", "robust", "opg", "none"),
                                  "vcov_type")
  search <- .latents_match_arg(args$search, c("informed", "random"), "search")
  random_covariance <- .latents_match_arg(
    args$random_covariance, c("varying", "equal", "proportional"), "random_covariance")
  residual_covariance <- .latents_match_arg(
    args$residual_covariance, c("none", "equal", "varying"), "residual_covariance")
  membership <- .mixture_as_formula(args$membership, "membership")
  has_random <- !vapply(random, is.null, logical(1))
  if (identical(random_covariance, "proportional")) {
    bad_argument(paste(
      "`random_covariance = \"proportional\"` is not available with several",
      "outcomes; use \"varying\" or \"equal\"."))
  }
  if (any(has_random & family != "gaussian")) {
    bad_argument(sprintf(paste(
      "With several outcomes, random effects are available for Gaussian outcomes",
      "only (%s %s not). Give `random` as a list with `NULL` for the others."),
      paste(outcomes[has_random & family != "gaussian"], collapse = ", "),
      if (sum(has_random & family != "gaussian") > 1L) "are" else "is"))
  }
  if (any(has_random) && (is.null(args$id) || !identical(class_level, "group"))) {
    bad_argument(paste(
      "Random effects (`random`) belong to the units of `id`, which then share",
      "one class: give `id` and `class_level = \"group\"`."))
  }
  if (!any(has_random) && (isTRUE(args$random_cross_covariance) ||
                             isTRUE(args$random_diagonal))) {
    bad_argument(paste("`random_cross_covariance` and `random_diagonal` describe the",
                       "random effects; give `random` as well."))
  }
  if (isTRUE(args$random_cross_covariance) && sum(has_random) < 2L) {
    bad_argument(paste(
      "`random_cross_covariance = TRUE` relates the random effects of different",
      "outcomes, and only one outcome has random effects: give `random` for a",
      "second outcome, or leave `random_cross_covariance` out."))
  }
  if (isTRUE(args$random_cross_covariance) && isTRUE(args$random_diagonal)) {
    bad_argument(paste("`random_diagonal = TRUE` sets every covariance of the random",
                       "effects to zero, so `random_cross_covariance` cannot be TRUE."))
  }
  # Occasion-specific residual variances belong to a Gaussian outcome with
  # random effects (a growth mixture), as for one outcome.
  by_occasion <- variance %in% c("occasion", "occasion_by_class")
  if (any(by_occasion & !(has_random & family == "gaussian"))) {
    bad_argument(sprintf(paste(
      "`variance = \"%s\"` gives each occasion its own residual variance in a",
      "growth mixture: it needs a Gaussian outcome with `random` (%s %s not)."),
      variance[by_occasion][[1L]],
      paste(outcomes[by_occasion & !(has_random & family == "gaussian")], collapse = ", "),
      if (sum(by_occasion & !(has_random & family == "gaussian")) > 1L) "are" else "is"))
  }
  if (any(by_occasion) && !identical(residual_covariance, "none")) {
    bad_argument(paste(
      "Occasion-specific residual variances (`variance = \"occasion\"`) are not",
      "combined with `residual_covariance`, whose matrix holds one residual",
      "variance per outcome."))
  }
  occasion_time <- stats::setNames(lapply(outcomes, function(outcome) {
    if (!variance[[outcome]] %in% c("occasion", "occasion_by_class")) return(NULL)
    .growth_occasion_time(variance[[outcome]], "none", args$residual_time,
                          random[[outcome]], formulas[[outcome]], args$data)
  }), outcomes)
  if (!identical(residual_covariance, "none")) {
    if (sum(family == "gaussian") < 2L) {
      bad_argument(paste("`residual_covariance` is the covariance of the residuals of",
                         "Gaussian outcomes; it needs at least two of them."))
    }
    explicit <- "variance" %in% given
    wanted <- if (identical(residual_covariance, "equal")) "equal" else "varying"
    if (explicit && any(variance[family == "gaussian"] != wanted)) {
      bad_argument(sprintf(paste(
        "With `residual_covariance = \"%s\"` the Gaussian outcomes' residual",
        "variances are part of the covariance matrix, which is %s: `variance`",
        "must be \"%s\" for them, or left out."), residual_covariance,
        if (identical(wanted, "equal")) "shared by the classes" else "one per class",
        wanted))
    }
    variance[family == "gaussian"] <- wanted
  }
  if (length(formulas) == 1L) {
    bad_argument(paste("A list `formula` with one outcome is a single-outcome model:",
                       "pass the formula itself."))
  }
  # One number of classes per outcome: each outcome has its own class variable
  # (R/growth-sequential.R).
  sizes <- as.integer(args$n_classes)
  sequential <- length(sizes) > 1L
  if (sequential) {
    .gsq_check(sizes, outcomes, family, class_level, args$id, membership,
               residual_covariance, random_covariance, any(has_random), given)
    if (any(has_random)) random_covariance <- "equal"
  }
  options <- list(family = family, variance = variance, thresholds = thresholds,
                  inflation = inflation, censoring = censoring, link = link,
                  common = common, random = random,
                  inflation_covariates = inflation_covariates,
                  occasion_time = occasion_time)
  spec <- .mvr_spec(formulas, args$data, prod(sizes), options, args$id,
                    class_level, membership, args$min_variance, missing,
                    residual_covariance, random_covariance, isTRUE(args$random_diagonal),
                    isTRUE(args$random_cross_covariance))
  n_starts <- as.integer(args$n_starts)
  max_iter <- as.integer(args$max_iter)
  fit <- .mixture_with_seed(args$seed, if (sequential) {
    .gsq_fit(spec, sizes, n_starts, max_iter, args$tol, select_start, search)
  } else .mvr_fit(spec, n_starts, max_iter, args$tol, select_start, search))
  fit$call <- call
  fit$settings <- list(n_starts = n_starts, max_iter = max_iter, tol = args$tol,
                       min_variance = args$min_variance, seed = args$seed,
                       select_start = select_start, search = search)
  if (!sequential && !identical(vcov_type, "none")) {
    fit$inference <- .mvr_inference(fit, vcov_type)
  }
  fit
}

#' Build the specification of a mixture regression with several outcomes
#'
#' Each outcome gets the specification of the single-outcome engine, built on
#' the rows that have it, with the classes' membership left to the joint
#' structure: the single-outcome identification guards (one binary outcome
#' per class assignment, and the like) do not apply to an outcome that is one
#' of several.
#'
#' @param formulas Named list of formulas.
#' @param data The data frame.
#' @param n_classes Number of classes.
#' @param options The per-outcome options (`family`, `variance`, ...).
#' @param id,class_level,membership,min_variance,missing As in
#'   `mixture_regression()`.
#' @param residual_covariance,random_covariance,random_diagonal,cross The
#'   covariance structure of the Gaussian block.
#' @return A list: `outcomes` (the outcomes' specifications, each with
#'   `unit_index`, `name` and `in_block`), `structure` (the units' class
#'   structure), `block` (or `NULL`), and what the methods read.
#' @noRd
.mvr_spec <- function(formulas, data, n_classes, options, id, class_level, membership,
                      min_variance, missing, residual_covariance, random_covariance,
                      random_diagonal, cross) {
  outcomes <- names(formulas)
  bad_argument <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  grouped <- identical(class_level, "group")
  if (grouped && is.null(id)) {
    bad_argument(paste("`class_level = \"group\"` assigns every row of a group to",
                       "one class, so it needs `id` naming the groups."))
  }
  if (!isTRUE(attr(stats::terms(membership), "intercept") == 1L)) {
    bad_argument("`membership` must keep its intercept.")
  }
  outcome_variables <- lapply(outcomes, function(outcome) {
    unique(c(all.vars(formulas[[outcome]]), all.vars(options$common[[outcome]] %||% ~1),
             all.vars(options$random[[outcome]] %||% ~1),
             all.vars(options$inflation_covariates[[outcome]] %||% ~1),
             options$occasion_time[[outcome]]))
  })
  shared_variables <- unique(c(id, all.vars(membership)))
  absent <- setdiff(c(shared_variables, unlist(outcome_variables)), names(data))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf("`data` has no column%s %s.",
                                if (length(absent) > 1L) "s" else "",
                                paste(sprintf("`%s`", absent), collapse = ", ")),
                        class = "latents_bad_data", call = NULL))
  }
  shared_complete <- stats::complete.cases(data[shared_variables])
  if (length(shared_variables) == 0L) shared_complete <- rep(TRUE, nrow(data))
  has <- lapply(outcome_variables, function(variables) {
    stats::complete.cases(data[variables]) & shared_complete
  })
  # A binomial row of zero trials has likelihood one whatever the class: it
  # is no observation of that outcome, and a unit with nothing else is no
  # unit of the fit.
  empty <- lapply(seq_along(outcomes), function(j) {
    if (!identical(options$family[[outcomes[[j]]]], "binomial")) return(integer())
    rows <- which(has[[j]])
    response <- stats::model.response(stats::model.frame(
      formulas[[outcomes[[j]]]], data[rows, , drop = FALSE], na.action = stats::na.pass))
    if (!is.matrix(response)) return(integer())
    rows[rowSums(response) == 0]
  })
  has <- Map(function(rows, without) {
    rows[without] <- FALSE
    rows
  }, has, empty)
  if (length(unlist(empty)) > 0L) {
    warning(warningCondition(sprintf(paste(
      "%d rows have a binomial outcome with zero trials (%s): they carry no",
      "information about it and are left out of that outcome, and a unit with no",
      "other response is left out of the fit."), length(unlist(empty)),
      paste(sprintf("%s: %d", outcomes, lengths(empty))[lengths(empty) > 0L],
            collapse = ", ")), class = "latents_rows_dropped", call = NULL))
  }
  incomplete <- !Reduce(`&`, Map(function(rows, without) {
    rows[without] <- TRUE
    rows
  }, has, empty))
  kept <- Reduce(`|`, has)
  if (any(incomplete)) {
    counts <- vapply(has, function(rows) sum(!rows), integer(1))
    detail <- paste(sprintf("%s: %d", outcomes, counts), collapse = ", ")
    if (identical(missing, "error")) {
      stop(errorCondition(sprintf(paste(
        "%d of %d rows have a missing value in a variable the model uses (rows",
        "without the outcome or its predictors, %s). Describe the missingness",
        "first; pass `missing = \"omit\"` to leave a row out of the outcomes it",
        "lacks."), sum(incomplete), nrow(data), detail),
        class = "latents_missing_data", call = NULL))
    }
    warning(warningCondition(sprintf(paste(
      "%d of %d rows have a missing value in a model variable. A row is left out",
      "of each outcome it lacks (%s) and of the fit when it has none (%d rows)."),
      sum(incomplete), nrow(data), detail, sum(!kept)),
      class = "latents_rows_dropped", call = NULL))
  }
  # An outcome measured once per unit and written on every row of the unit
  # is one observation, not one per row.
  if (grouped) {
    has <- stats::setNames(lapply(seq_along(outcomes), function(j) {
      .mvr_once_per_unit(formulas[[outcomes[[j]]]], data, has[[j]], data[[id]],
                         lapply(options[c("common", "random", "inflation_covariates",
                                          "occasion_time")], `[[`, outcomes[[j]]))
    }), names(has))
    kept <- Reduce(`|`, has)
  }
  kept_rows <- which(kept)
  if (length(kept_rows) == 0L) {
    stop(errorCondition("No row has an outcome with its predictors.",
                        class = "latents_bad_data", call = NULL))
  }
  unit_values <- if (grouped) data[[id]][kept_rows] else kept_rows
  unit_levels <- sort(unique(unit_values))
  unit_of_row <- match(unit_values, unit_levels)
  n_units <- length(unit_levels)
  if (n_units <= n_classes) {
    stop(errorCondition(sprintf("%d %s cannot support %d classes.", n_units,
                                if (grouped) "groups" else "rows", n_classes),
                        class = "latents_bad_data", call = NULL))
  }
  membership_design <- .mixture_membership_design(membership,
                                                  data[kept_rows, , drop = FALSE])
  w <- if (grouped) {
    .mixture_group_design(membership_design$matrix, unit_of_row, "membership")
  } else membership_design$matrix
  no_formula <- stats::as.formula("~ 1", env = baseenv())
  specs <- lapply(seq_along(outcomes), function(j) {
    outcome <- outcomes[[j]]
    rows <- which(has[[j]])
    family <- options$family[[outcome]]
    if (length(rows) < 1L + .mixture_normal(family)) {
      stop(errorCondition(sprintf(paste(
        "The outcome %s has %d complete row%s, too few to estimate its",
        "regression."), outcome, length(rows), if (length(rows) == 1L) "" else "s"),
        class = "latents_bad_data", call = NULL))
    }
    spec <- .mixture_spec(
      formulas[[outcome]], data[rows, , drop = FALSE], 1L, family, NULL, "observation",
      1L, options$common[[outcome]], no_formula, no_formula,
      # Under conditional independence (the starts) an outcome with occasion
      # variances has one residual variance, or one per class.
      switch(options$variance[[outcome]], occasion = "equal",
             occasion_by_class = "varying", options$variance[[outcome]]),
      min_variance, "error",
      random = options$random[[outcome]],
      thresholds = options$thresholds[[outcome]], inflation = options$inflation[[outcome]],
      inflation_covariates = options$inflation_covariates[[outcome]],
      censoring = if (identical(family, "censored_normal")) options$censoring[[outcome]],
      link = options$link[[outcome]], joint = TRUE)
    # An outcome on few rows is accepted when they can carry its own
    # parameters: a coefficient per column and a variance, dispersion or
    # precision.
    own <- ncol(spec$x) + ncol(spec$z) +
      (.mixture_normal(family) || .mixture_overdispersed(family) || .mixture_beta(family))
    if (spec$n < own) {
      stop(errorCondition(sprintf(paste(
        "The outcome %s has %d complete row%s for the %d parameters of its",
        "regression in one class."), outcome, spec$n, if (spec$n == 1L) "" else "s", own),
        class = "latents_bad_data", call = NULL))
    }
    spec$n_classes <- n_classes
    # The classes' probabilities belong to the joint structure: the
    # outcome's own membership intercepts are never free (`.mvr_own()`).
    spec$w <- matrix(1, spec$n, 1L, dimnames = list(NULL, "(Intercept)"))
    spec$intercept_only <- TRUE
    spec$kept_rows <- rows[spec$kept_rows]
    spec$unit_index <- unit_of_row[match(spec$kept_rows, kept_rows)]
    spec$units_present <- sort(unique(spec$unit_index))
    spec$name <- outcome
    spec$acceleration <- "none"
    if (!is.null(options$occasion_time[[outcome]])) {
      spec$occasion <- .mvr_occasions(
        data[[options$occasion_time[[outcome]]]][spec$kept_rows],
        options$occasion_time[[outcome]], spec$unit_index, n_units,
        identical(options$variance[[outcome]], "occasion_by_class"), outcome)
    }
    spec
  })
  names(specs) <- outcomes
  gaussian <- vapply(specs, function(spec) identical(spec$family, "gaussian"), logical(1))
  with_random <- vapply(specs, function(spec) !is.null(spec$random_design), logical(1))
  blocked <- any(with_random) || !identical(residual_covariance, "none")
  specs <- Map(function(spec, member) {
    spec$in_block <- member
    spec
  }, specs, blocked & gaussian)
  block <- if (blocked) {
    .mtraj_block(specs[blocked & gaussian], n_units, n_classes, residual_covariance,
                 random_covariance, random_diagonal, cross)
  }
  if (blocked) .mtraj_check_identified(block)
  # With a class per row, `id` names the independent units of the robust
  # covariance, as for one outcome.
  cluster_index <- if (!grouped && !is.null(id)) {
    match(data[[id]][kept_rows], sort(unique(data[[id]][kept_rows])))
  }
  .mvr_check_table(specs, n_classes, n_units, grouped, ncol(w))
  list(outcomes = specs, cluster_index = cluster_index, outcome_names = outcomes,
       n_outcomes = length(outcomes),
       n_classes = n_classes,
       structure = list(nesting = "observation", n_classes = n_classes, w = w,
                        intercept_only = ncol(w) == 1L &&
                          identical(colnames(w), "(Intercept)"),
                        n = n_units),
       block = block, n_units = n_units, unit_levels = unit_levels, id = id,
       class_level = class_level, nesting = if (grouped) "group" else "observation",
       membership = membership, membership_design = membership_design,
       kept_rows = kept_rows, unit_of_row = unit_of_row,
       n_observations = sum(vapply(specs, `[[`, integer(1), "n")),
       residual_covariance = residual_covariance, random_covariance = random_covariance,
       random_diagonal = random_diagonal, random_cross_covariance = cross)
}

#' The rows of an outcome that is measured once per unit
#'
#' An outcome whose regression is an intercept alone (no predictor, offset,
#' shared coefficient, random effect or occasion) says nothing about how its
#' rows differ within a unit. When no unit's rows differ and some unit has
#' several, the column is a unit-level value written on each of the unit's
#' rows (the usual long layout of a distal outcome), and counting every row
#' would enter P(u | class) once per row: the classes would be pulled
#' towards the outcome and its standard errors shrunk by the square root of
#' the rows per unit (review 2026-12-13). The first of each unit's rows is
#' kept. Rows that differ within some unit are repeated measures of the
#' outcome, independent within a class, and are all kept, as before.
#' @param formula The outcome's formula.
#' @param data The data.
#' @param rows Logical over the rows of `data`: the outcome's complete rows.
#' @param unit The unit of every row of `data`.
#' @param extras The outcome's other model parts, each `NULL` when absent.
#' @return `rows`, with the later rows of every unit dropped when the
#'   outcome is one value per unit.
#' @noRd
.mvr_once_per_unit <- function(formula, data, rows, unit, extras) {
  terms <- stats::terms(formula)
  plain <- length(attr(terms, "term.labels")) == 0L && is.null(attr(terms, "offset")) &&
    all(vapply(extras, function(part) {
      is.null(part) || (inherits(part, "formula") && length(all.vars(part)) == 0L)
    }, logical(1)))
  at <- which(rows)
  later <- duplicated(unit[at])
  if (!plain || !any(later)) return(rows)
  response <- stats::model.response(stats::model.frame(
    formula, data[at, , drop = FALSE], na.action = stats::na.pass))
  value <- if (is.matrix(response)) do.call(paste, as.data.frame(response)) else
    as.character(response)
  # A unit's rows agree when each equals the unit's first.
  first <- match(unit[at], unit[at])
  if (!all(value == value[first])) return(rows)
  rows[at[later]] <- FALSE
  rows
}

#' The occasions of an outcome with occasion-specific residual variances
#'
#' The occasions are the distinct values of the time column on the outcome's
#' rows, in increasing order; each must be observed on at least a tenth of
#' the units and on at least two, as for one outcome
#' (`.growth_occasion_spec()`).
#' @param times The time column on the outcome's rows.
#' @param time Its name.
#' @param unit_index The unit of each row.
#' @param n_units Number of units of the fit.
#' @param by_class Whether each class has its own variances.
#' @param outcome The outcome's name, for the message.
#' @param levels The occasions of a fit, for new data; `NULL` in a fit.
#' @return A list of `time`, `levels`, `index` (one per row), `labels`
#'   (`"time=2"`) and `by_class`; raises `latents_bad_data`.
#' @noRd
.mvr_occasions <- function(times, time, unit_index, n_units, by_class, outcome,
                           levels = NULL) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (anyNA(times) || any(!is.finite(times))) {
    refuse(sprintf("The occasion column `%s` must be finite on every row of %s.", time,
                   outcome))
  }
  fitted <- !is.null(levels)
  levels <- levels %||% sort(unique(times))
  index <- match(times, levels)
  if (anyNA(index)) {
    refuse(sprintf(paste(
      "`%s` has values that are not occasions of the fit (%s): the residual",
      "variance of %s there is not estimated."), time,
      paste(format(utils::head(unique(times[is.na(index)]), 3L)), collapse = ", "), outcome))
  }
  seen <- unique(data.frame(unit = unit_index, occasion = index))
  coverage <- tabulate(seen$occasion, length(levels))
  needed <- max(2, 0.1 * n_units)
  if (!fitted && any(coverage < needed)) {
    sparse <- levels[coverage < needed]
    refuse(sprintf(paste(
      "Occasion-specific residual variances need each occasion (a distinct",
      "value of `%s`) observed on at least a tenth of the units and on at least",
      "two; %d of the %d values of %s %s fewer (for example %s). Round the times",
      "to their occasions, or use `variance = \"varying\"` or `\"equal\"`."), time,
      length(sparse), length(levels), outcome,
      if (length(sparse) == 1L) "has" else "have",
      paste(format(utils::head(sparse, 3L)), collapse = ", ")))
  }
  list(time = time, levels = levels, index = index,
       labels = sprintf("%s=%s", time, format(levels, trim = TRUE)), by_class = by_class)
}

#' Refuse a model with more parameters than the outcomes' joint table has
#' free cells
#'
#' When every unit is one row with every outcome, every outcome is
#' categorical (binomial with one number of trials, ordinal or nominal) and
#' nothing varies between rows (intercepts only, no membership covariate),
#' the data are one contingency table of the outcomes: its cells less one
#' bound the number of parameters the likelihood can tell apart. Two binary
#' outcomes in two classes have five parameters for three free cells.
#' Models outside this case are checked at the estimate
#' (`.mvr_locally_identified()`).
#' @param specs The outcomes' specifications.
#' @param n_classes,n_units Numbers of classes and units.
#' @param grouped Whether a unit is a group of rows.
#' @param n_membership Number of columns of the membership design.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.mvr_check_table <- function(specs, n_classes, n_units, grouped, n_membership) {
  if (grouped || n_membership > 1L || n_classes < 2L) return(invisible(NULL))
  cells <- vapply(specs, function(spec) {
    constant <- spec$n == n_units && ncol(spec$z) == 0L &&
      all(colnames(spec$x) == "(Intercept)") && length(unique(spec$offset)) == 1L
    if (!constant) return(NA_real_)
    switch(spec$family,
           binomial = if (length(unique(spec$trials)) == 1L) spec$trials[[1L]] + 1 else
             NA_real_,
           ordinal = , nominal = as.numeric(spec$n_categories), NA_real_)
  }, numeric(1))
  if (anyNA(cells)) return(invisible(NULL))
  parameters <- sum(vapply(specs, function(spec) {
    # Shared ordinal thresholds leave each class but the first its level.
    shared <- identical(spec$family, "ordinal") && identical(spec$thresholds, "equal")
    if (shared) cells[[spec$name]] - 1 + n_classes - 1 else
      (cells[[spec$name]] - 1) * n_classes
  }, numeric(1))) + n_classes - 1
  if (prod(cells) - 1 < parameters) {
    stop(errorCondition(sprintf(paste(
      "The outcomes' joint table has %g free cells, fewer than the %g parameters",
      "of %d classes: the model is not identified. Use fewer classes, more",
      "outcomes, or predictors."), prod(cells) - 1, parameters, n_classes),
      class = "latents_not_identified", call = NULL))
  }
  invisible(NULL)
}

#' The specification without its Gaussian block
#'
#' The model EM runs on: the Gaussian outcomes conditionally independent,
#' without random effects.
#' @param spec The specification.
#' @return The specification with `block = NULL` and no outcome in a block.
#' @noRd
.mvr_independent <- function(spec) {
  spec$block <- NULL
  spec$outcomes <- lapply(spec$outcomes, function(outcome) {
    outcome$in_block <- FALSE
    outcome
  })
  spec
}

#' Residuals of the block's outcomes, stacked as the block has them
#' @param spec The specification.
#' @param params The parameter list.
#' @return Stacked rows by classes.
#' @noRd
.mvr_block_residual <- function(spec, params) {
  block <- spec$block
  residual <- matrix(0, nrow(block$stacked), spec$n_classes)
  members <- block$members
  filled <- lapply(seq_along(members), function(b) {
    outcome <- spec$outcomes[[members[[b]]]]
    values <- outcome$y - .mixture_linear_predictors(outcome, params$outcomes[[members[[b]]]])
    list(at = block$at[[b]], values = values[block$position[[b]], , drop = FALSE])
  })
  Reduce(function(matrix_so_far, piece) {
    matrix_so_far[piece$at, ] <- piece$values
    matrix_so_far
  }, filled, residual)
}

#' The E-step of the joint model
#'
#' @param spec The specification.
#' @param params The parameter list: `outcomes` (one parameter list per
#'   outcome), `gamma` and, with a block, `block`.
#' @param derivatives Whether to keep the block's derivatives (for scores).
#' @return The structure's expectation (`log_likelihood`,
#'   `unit_log_likelihood`, `tau`, `log_prior`), with `block` when asked.
#' @noRd
.mvr_expectation <- function(spec, params, derivatives = FALSE) {
  log_density <- matrix(0, spec$n_units, spec$n_classes)
  pieces <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    # An outcome without rows (new data that lack it) adds nothing.
    if (isTRUE(outcome$in_block) || outcome$n == 0L) return(NULL)
    list(units = outcome$units_present,
         values = rowsum(.mixture_log_density(outcome, params$outcomes[[name]]),
                         outcome$unit_index, reorder = TRUE))
  })
  log_density <- Reduce(function(total, piece) {
    if (is.null(piece)) return(total)
    total[piece$units, ] <- total[piece$units, , drop = FALSE] + piece$values
    total
  }, pieces, log_density)
  evaluation <- NULL
  if (!is.null(spec$block)) {
    evaluation <- .mtraj_evaluate(spec$block, params$block,
                                  .mvr_block_residual(spec, params), derivatives)
    log_density <- log_density + evaluation$log_density
  }
  expectation <- .mixture_structure_expectation(spec$structure, params, log_density)
  if (derivatives) expectation$block <- evaluation
  expectation
}

#' One M-step under conditional independence
#' @param spec The specification (without a block).
#' @param params The parameter list.
#' @param expectation Its E-step.
#' @return The updated parameter list.
#' @noRd
.mvr_maximization <- function(spec, params, expectation) {
  params$outcomes <- stats::setNames(lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    tau <- expectation$tau[outcome$unit_index, , drop = FALSE]
    updated <- .mixture_update_regression(outcome, params$outcomes[[name]], tau)
    .mixture_update_variance(outcome, updated, tau)
  }), spec$outcome_names)
  .mixture_update_mixing(spec$structure, params, expectation)
}

#' Neutral parameters to seed the first M-step
#' @param spec The specification.
#' @return A parameter list.
#' @noRd
.mvr_null_params <- function(spec) {
  list(outcomes = lapply(spec$outcomes, function(outcome) {
         params <- .mixture_null_params(outcome)
         params$gamma <- matrix(0, 1L, spec$n_classes)
         params
       }),
       gamma = matrix(0, ncol(spec$structure$w), spec$n_classes))
}

#' Standardized features of the units, for the informed starts
#'
#' Each outcome's mean within the unit and, when the units have several
#' rows, its least-squares slope on the outcome's first numeric predictor;
#' then the membership covariates.
#' @param spec The specification.
#' @return A numeric matrix with one row per unit.
#' @noRd
.mvr_features <- function(spec) {
  per_outcome <- lapply(spec$outcomes, function(outcome) {
    working <- if (identical(outcome$family, "binomial")) {
      outcome$y / pmax(outcome$trials, 1)
    } else if (outcome$family %in% c("poisson", "negative_binomial", "zero_inflated_poisson",
                                     "zero_inflated_negative_binomial")) {
      log1p(outcome$y)
    } else as.numeric(outcome$y)
    sizes <- tabulate(outcome$unit_index, spec$n_units)
    level <- rep(NA_real_, spec$n_units)
    level[outcome$units_present] <- drop(rowsum(working, outcome$unit_index,
                                                reorder = TRUE)) / sizes[outcome$units_present]
    slopes <- outcome$x[, colnames(outcome$x) != "(Intercept)", drop = FALSE]
    if (identical(spec$nesting, "observation") || ncol(slopes) == 0L ||
        stats::median(sizes[sizes > 0L]) < 3) {
      return(matrix(level, ncol = 1L))
    }
    time <- slopes[, 1L]
    centred_time <- time - (rowsum(time, outcome$unit_index, reorder = TRUE) /
                              sizes[outcome$units_present])[match(outcome$unit_index,
                                                                  outcome$units_present)]
    centred_outcome <- working - level[outcome$unit_index]
    slope <- rep(NA_real_, spec$n_units)
    slope[outcome$units_present] <-
      drop(rowsum(centred_time * centred_outcome, outcome$unit_index, reorder = TRUE)) /
      pmax(drop(rowsum(centred_time^2, outcome$unit_index, reorder = TRUE)),
           .Machine$double.eps)
    cbind(level, slope)
  })
  w <- spec$structure$w
  features <- unname(cbind(do.call(cbind, per_outcome),
                           w[, colnames(w) != "(Intercept)", drop = FALSE]))
  # A unit without an outcome sits at that feature's mean.
  features <- apply(features, 2L, function(column) {
    column[!is.finite(column)] <- mean(column[is.finite(column)])
    column
  })
  features <- matrix(features, spec$n_units)
  spread <- apply(features, 2L, stats::sd)
  usable <- is.finite(spread) & spread > 0
  scale(features[, usable, drop = FALSE])
}

#' Run EM from a partition of the units
#' @param spec The specification without its block.
#' @param params Starting parameters.
#' @param max_iter,tol EM limits.
#' @return A list with `params`, `expectation`, `converged`, `iterations` and
#'   `degenerate`.
#' @noRd
.mvr_em <- function(spec, params, max_iter, tol) {
  fit <- .latents_em(params, function(point) .mvr_expectation(spec, point),
                     function(point, expectation) .mvr_maximization(spec, point, expectation),
                     max_iter, tol, .mixture_em_settings(stop_scale = spec$n_observations))
  list(params = fit$state, expectation = fit$expectation, converged = fit$converged,
       iterations = fit$iterations, degenerate = .mvr_degenerate(spec, fit$state,
                                                                 fit$expectation))
}

#' Whether a class emptied, a residual variance reached its floor, a beta
#' precision its ceiling, or the residual covariance matrix collapsed
#'
#' A residual covariance matrix is singular when a diagonal of its factor is
#' on its floor, though every variance on its own diagonal stays positive
#' (two outcomes that are copies of one another).
#' @noRd
.mvr_degenerate <- function(spec, params, expectation) {
  sizes <- colSums(expectation$tau)
  collapsed <- vapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    (.mixture_normal(outcome$family) && !isTRUE(outcome$in_block) &&
       any(params$outcomes[[name]]$sigma2 <= outcome$min_variance * (1 + 1e-8))) ||
      # A beta class that fits its rows exactly: the precision at its ceiling.
      (.mixture_beta(outcome$family) &&
         any(params$outcomes[[name]]$sigma2 >= outcome$precision_ceiling * (1 - 1e-6)))
  }, logical(1))
  floored <- !is.null(spec$block) && !is.null(params$block) &&
    any(vapply(seq_along(params$block$sigma), function(class) {
      floor <- if (spec$block$full_sigma) spec$block$sigma_floor else
        spec$block$sigma_floor[spec$block$sigma_member]
      any(diag(params$block$sigma[[class]]) <= exp(2 * floor) * (1 + 1e-6)) ||
        any(diag(params$block$sigma_factor[[class]]) <= exp(floor) * (1 + 1e-6))
    }, logical(1)))
  any(sizes < 1) || any(collapsed) || floored || !is.finite(expectation$log_likelihood)
}

#' The coordinates of an outcome's packed vector that are its own
#'
#' The single-outcome engine packs membership intercepts, which here belong
#' to the joint structure, and a block outcome's residual standard
#' deviation, which the block holds.
#' @param outcome The outcome's specification.
#' @param names The names of its packed vector.
#' @return A logical vector over `names`.
#' @noRd
.mvr_own <- function(outcome, names) {
  !startsWith(names, "membership.") &
    !(isTRUE(outcome$in_block) & startsWith(names, "log_sigma."))
}

#' Pack every free parameter into one named vector
#'
#' Outcome by outcome the single-outcome engine's packed vector, named
#' `<outcome>.<its name>` (a block outcome without its residual standard
#' deviation, which the block holds); then the block's covariance
#' parameters; then the membership coefficients.
#' @param spec The specification.
#' @param params The parameter list.
#' @return A named numeric vector.
#' @noRd
.mvr_pack <- function(spec, params) {
  outcomes <- unlist(lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    theta <- .mixture_pack(outcome, params$outcomes[[name]])
    theta <- theta[.mvr_own(outcome, names(theta))]
    if (length(theta) == 0L) return(numeric())
    stats::setNames(theta, paste(name, names(theta), sep = "."))
  }))
  c(outcomes, if (!is.null(spec$block)) .mtraj_pack(spec$block, params$block),
    .mixture_structure_pack(spec$structure, params))
}

#' Where each packed coordinate belongs
#' @param spec The specification.
#' @param params A parameter list (for the shapes).
#' @return A data frame with one row per packed coordinate: `name`, `kind`
#'   (`"outcome"`, `"block"` or `"membership"`), `part` (the outcome's name;
#'   the kind otherwise) and `local` (the name within the part). The kind is
#'   what tells the parts apart: an outcome may be called `block` or
#'   `membership`.
#' @noRd
.mvr_layout <- function(spec, params) {
  parts <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    local <- names(.mixture_pack(outcome, params$outcomes[[name]]))
    local <- local[.mvr_own(outcome, local)]
    data.frame(kind = rep("outcome", length(local)), part = rep(name, length(local)),
               local = local)
  })
  block <- if (!is.null(spec$block)) {
    data.frame(kind = "block", part = "block",
               local = names(.mtraj_pack(spec$block, params$block)))
  }
  mixing <- names(.mixture_structure_pack(spec$structure, params))
  layout <- rbind(do.call(rbind, parts), block,
                  data.frame(kind = rep("membership", length(mixing)),
                             part = rep("membership", length(mixing)), local = mixing))
  layout$name <- ifelse(layout$kind == "outcome",
                        paste(layout$part, layout$local, sep = "."), layout$local)
  layout[c("name", "kind", "part", "local")]
}

#' The packed coordinates of one outcome
#' @param layout `.mvr_layout()`.
#' @param name The outcome.
#' @return Positions in the packed vector.
#' @noRd
.mvr_outcome_at <- function(layout, name) {
  which(layout$kind == "outcome" & layout$part == name)
}

#' Unpack a packed vector into a parameter list
#' @param spec The specification.
#' @param theta The packed vector.
#' @param template A parameter list with the right shapes.
#' @return A parameter list.
#' @noRd
.mvr_unpack <- function(spec, theta, template) {
  layout <- .mvr_layout(spec, template)
  stopifnot("the packed vector must have one value per free parameter" =
              length(theta) == nrow(layout))
  params <- template
  block_values <- if (!is.null(spec$block)) {
    .mtraj_unpack(spec$block, unname(theta[layout$kind == "block"]))
  }
  params$outcomes <- stats::setNames(lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    current <- template$outcomes[[name]]
    full <- .mixture_pack(outcome, current)
    full[.mvr_own(outcome, names(full))] <- theta[.mvr_outcome_at(layout, name)]
    unpacked <- .mixture_unpack(outcome, full, current)
    if (isTRUE(outcome$in_block)) {
      # The outcome's residual variance; with occasion variances the mean of
      # its occasions' (the block holds each): a summary for the collapse
      # check and the starts, not a parameter of the model. The tables read
      # the block's matrices.
      b <- match(name, spec$block$members)
      own <- if (spec$block$full_sigma) b else which(spec$block$sigma_member == b)
      unpacked$sigma2 <- vapply(block_values$sigma, function(matrix) {
        mean(diag(matrix)[own])
      }, numeric(1))
    }
    unpacked
  }), spec$outcome_names)
  if (!is.null(spec$block)) params$block <- block_values
  .mixture_structure_unpack(spec$structure, unname(theta[layout$kind == "membership"]),
                            params)
}

#' Per-unit analytic scores
#'
#' An outcome outside the block has the single-outcome engine's row scores
#' at the joint posteriors, summed to units; a block outcome's coefficients
#' have the block's derivative in the linear predictor; the block's
#' covariance parameters and the membership coefficients have their own.
#' @param spec The specification.
#' @param params The parameter list.
#' @param expectation `.mvr_expectation(derivatives = TRUE)`.
#' @return Units by packed coordinates.
#' @noRd
.mvr_unit_scores <- function(spec, params, expectation) {
  tau <- expectation$tau
  to_units <- function(scores, outcome) {
    out <- matrix(0, spec$n_units, ncol(scores))
    out[outcome$units_present, ] <- rowsum(scores, outcome$unit_index, reorder = TRUE)
    out
  }
  outcomes <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    row_tau <- tau[outcome$unit_index, , drop = FALSE]
    if (!isTRUE(outcome$in_block)) {
      own <- .mixture_unit_scores(outcome, params$outcomes[[name]],
                                  list(tau = row_tau,
                                       log_prior = matrix(0, outcome$n, spec$n_classes)))
      return(to_units(own[, .mvr_own(outcome, colnames(own)), drop = FALSE], outcome))
    }
    b <- match(name, spec$block$members)
    gradient <- matrix(0, outcome$n, spec$n_classes)
    gradient[spec$block$position[[b]], ] <- expectation$block$eta[spec$block$at[[b]], ,
                                                                   drop = FALSE]
    weighted <- row_tau * gradient
    to_units(cbind(do.call(cbind, lapply(seq_len(spec$n_classes), function(k) {
      outcome$x * weighted[, k]
    })), outcome$z * rowSums(weighted)), outcome)
  })
  scores <- cbind(do.call(cbind, outcomes),
                  if (!is.null(spec$block)) .mtraj_scores(spec$block, expectation$block, tau),
                  .mixture_structure_scores(spec$structure, expectation))
  colnames(scores) <- names(.mvr_pack(spec, params))
  scores
}

#' Bounds and typical magnitudes of the packed vector
#'
#' Lower bounds: a residual standard deviation, a dispersion and a factor's
#' diagonal on their floors. A zero-inflation logit keeps the bounds EM gives
#' it, on both sides, and a beta precision its ceiling. The typical magnitude of a coordinate (`parscale`) is
#' the unit it is measured in: the outcome's standard deviation for the
#' coefficients of a Gaussian or censored-normal outcome and for the elements
#' of the covariance factors below the diagonal, one otherwise. The
#' quasi-Newton finish works in those units, so the fit does not depend on
#' the units of an outcome.
#' @param spec The specification.
#' @param params A parameter list (for the shapes).
#' @return A list of `lower`, `upper` and `parscale`, one value per packed
#'   coordinate.
#' @noRd
.mvr_bounds <- function(spec, params) {
  layout <- .mvr_layout(spec, params)
  of_outcome <- layout$kind == "outcome"
  lower <- rep(-Inf, nrow(layout))
  upper <- rep(Inf, nrow(layout))
  parscale <- rep(1, nrow(layout))
  if (!is.null(spec$block)) {
    lower[layout$kind == "block"] <- .mtraj_lower(spec$block)
    parscale[layout$kind == "block"] <- .mtraj_parscale(spec$block)
  }
  floors <- vapply(spec$outcomes, function(outcome) 0.5 * log(outcome$min_variance),
                   numeric(1))
  spread <- vapply(spec$outcomes, function(outcome) {
    value <- if (.mixture_normal(outcome$family)) stats::sd(outcome$y) else 1
    if (is.finite(value) && value > 0) value else 1
  }, numeric(1))
  variance <- of_outcome & startsWith(layout$local, "log_sigma.")
  lower[variance] <- floors[layout$part[variance]]
  lower[of_outcome & startsWith(layout$local, "log_dispersion.")] <-
    log(.latents_min_dispersion)
  # A beta outcome's precisions keep their ceiling
  # (`.latents_beta_precision_ceiling()`).
  precision <- of_outcome & startsWith(layout$local, "log_precision.")
  upper[precision] <- vapply(spec$outcomes[layout$part[precision]], function(outcome) {
    log(outcome$precision_ceiling)
  }, numeric(1))
  inflation <- of_outcome & grepl("^logit_inflation\\.(class_[0-9]+|all)$", layout$local)
  lower[inflation] <- .latents_min_inflation_logit
  upper[inflation] <- -.latents_min_inflation_logit
  coefficient <- of_outcome & startsWith(layout$local, "coefficient.")
  parscale[coefficient] <- spread[layout$part[coefficient]]
  list(lower = lower, upper = upper, parscale = parscale)
}

#' Finish a start on the full likelihood by quasi-Newton
#'
#' The block's covariance parameters start from the fit without them
#' (`.mtraj_start()`); L-BFGS-B with the analytic gradient then maximizes the
#' likelihood of the whole model within `.mvr_bounds()`, each coordinate in
#' its own unit.
#' @param spec The specification, with its block.
#' @param params The parameters of the fit under conditional independence.
#' @param max_iter Iteration limit.
#' @param tol Convergence tolerance, per observed value.
#' @param initialize Whether the block's covariance parameters are started
#'   from the outcomes' residual variances (a start from EM), or kept (a
#'   restart from a point of the full model).
#' @return A list with `params`, `expectation`, `converged` and `iterations`.
#' @noRd
.mvr_finish <- function(spec, params, max_iter, tol, initialize = TRUE) {
  block <- spec$block
  if (!is.null(block) && initialize) {
    variances <- vapply(block$members, function(name) params$outcomes[[name]]$sigma2,
                        numeric(spec$n_classes))
    start <- .mtraj_start(block, t(matrix(variances, spec$n_classes, block$n_members)))
    params$block <- .mtraj_unpack(block, .mtraj_pack(block, start))
  }
  theta <- .mvr_pack(spec, params)
  bounds <- .mvr_bounds(spec, params)
  value <- function(v) {
    current <- .mvr_expectation(spec, .mvr_unpack(spec, v, params))$log_likelihood
    if (is.finite(current)) -current else .Machine$double.xmax / 1e10
  }
  gradient <- function(v) {
    current <- .mvr_unpack(spec, v, params)
    scores <- .mvr_unit_scores(spec, current, .mvr_expectation(spec, current, TRUE))
    total <- -colSums(scores)
    # Where the likelihood is not defined the value above is a wall; the
    # search needs a finite slope to step back from it.
    total[!is.finite(total)] <- 0
    total
  }
  # L-BFGS-B stops when a step changes the likelihood by a thousandth of what
  # stops EM (`tol` per observed value): a quasi-Newton step is far longer
  # than an EM step, and an estimate on a bound would otherwise creep.
  finish <- .latents_quasi_newton(
    theta, bounds$lower, value, gradient, tol,
    list(maxit = max(max_iter, 1L), pgtol = 0,
         factr = max(10, 1e-3 * tol / .Machine$double.eps)),
    scale = spec$n_observations, parscale = bounds$parscale, upper = bounds$upper)
  if (finish$improved) params <- .mvr_unpack(spec, finish$par, params)
  list(params = params, expectation = .mvr_expectation(spec, params),
       converged = finish$improved && finish$converged, iterations = NA_integer_)
}

#' Newton steps on the full likelihood from a converged start
#'
#' EM and L-BFGS-B stop on the change of the likelihood, which leaves the
#' scores small but not zero. Newton's method with the observed information
#' (the Jacobian of the analytic score) takes the reported start to the
#' maximum itself. A step is halved until the likelihood does not fall and
#' stays within the bounds of the quasi-Newton finish (`.mvr_bounds()`);
#' coordinates on a bound are held; where the information is not positive
#' definite the start is returned as it is (`.mvr_settle()` then looks at
#' the curvature).
#' @param spec The specification.
#' @param params The parameters of a converged start.
#' @param max_steps Limit on the Newton steps.
#' @param score_tolerance The largest absolute total score at which to stop.
#' @return A list with `params` and `expectation`.
#' @noRd
.mvr_newton <- function(spec, params, max_steps = 5L, score_tolerance = 1e-7) {
  score_at <- function(point) {
    current <- .mvr_unpack(spec, point, params)
    .mvr_unit_scores(spec, current, .mvr_expectation(spec, current, TRUE))
  }
  value_at <- function(point) {
    .mvr_expectation(spec, .mvr_unpack(spec, point, params))$log_likelihood
  }
  bounds <- .mvr_bounds(spec, params)
  theta <- .mvr_pack(spec, params)
  value <- value_at(theta)
  # A genuine loop: each step starts from the point the last one reached.
  for (step in seq_len(max_steps)) {
    scores <- score_at(theta)
    free <- !.mvr_held(spec, .mvr_unpack(spec, theta, params), theta)
    total <- colSums(scores)
    if (!any(free) || any(!is.finite(total)) ||
        max(abs(total[free])) <= score_tolerance) break
    information <- .inference_score_information(
      function(point) colSums(score_at(point)), theta, 1e-3, scheme = "central",
      h_rule = "scaled", scale = 1 / sqrt(colSums(scores^2)))[free, free, drop = FALSE]
    scale <- 1 / sqrt(pmax(diag(information), .Machine$double.xmin))
    conditioned <- information * tcrossprod(scale)
    if (any(!is.finite(conditioned)) ||
        !.inference_positive_definite(conditioned, "min_le_eps_maxabs")) break
    direction <- numeric(length(theta))
    direction[free] <- scale * drop(chol2inv(chol(conditioned)) %*% (scale * total[free]))
    halvings <- 0:8
    candidates <- lapply(halvings, function(halving) {
      pmin(pmax(theta + direction / 2^halving, bounds$lower), bounds$upper)
    })
    # The first step length that does not lower the likelihood.
    accepted <- Find(function(candidate) {
      reached <- value_at(candidate)
      is.finite(reached) && reached >= value - 1e-10 * max(1, abs(value))
    }, candidates)
    if (is.null(accepted)) break
    theta <- accepted
    value <- value_at(theta)
  }
  params <- .mvr_unpack(spec, theta, params)
  list(params = params, expectation = .mvr_expectation(spec, params))
}

#' The classes in their reported order
#'
#' By decreasing size; classes of one size (to eight decimals of the
#' expected count) by their class-specific coefficients, outcome by outcome
#' in increasing order. The order then depends on the estimates alone, not on
#' the start that reached them.
#' @param spec The specification.
#' @param params The parameter list.
#' @return The parameter list with its classes relabelled.
#' @noRd
.mvr_canonical <- function(spec, params) {
  k <- spec$n_classes
  if (k == 1L) return(params)
  sizes <- colSums(.mvr_expectation(spec, params)$tau)
  keys <- unlist(lapply(spec$outcome_names, function(name) {
    beta <- params$outcomes[[name]]$beta
    if (!is.numeric(beta) || length(beta) == 0L || length(beta) %% k != 0L) return(NULL)
    by_class <- matrix(beta, ncol = k)
    lapply(seq_len(nrow(by_class)), function(row) signif(by_class[row, ], 8L))
  }), recursive = FALSE)
  class_order <- do.call(order, c(list(-round(sizes, 8)), keys, list(seq_len(k))))
  .mvr_permute(spec, params, class_order)
}

#' Curvature of the likelihood at a point
#'
#' The observed information on the coordinates that are not held, each
#' coordinate in the unit of its own diagonal (so that no coordinate's unit
#' decides an eigenvalue), and the direction of its most negative
#' eigenvalue: a point with a direction of positive curvature of the
#' likelihood is a saddle, not a maximum.
#' @param spec The specification.
#' @param params The parameter list.
#' @return A list: `theta`, `scores` (units by coordinates), `held`,
#'   `information` (all coordinates), `suspect` (whether an eigenvalue of the
#'   information is negative beyond the error of its differences), `singular`
#'   (whether one is zero within that error) and `direction` (packed; zero on
#'   the held coordinates).
#' @noRd
.mvr_curvature <- function(spec, params) {
  theta <- .mvr_pack(spec, params)
  score_at <- function(point) {
    current <- .mvr_unpack(spec, point, params)
    .mvr_unit_scores(spec, current, .mvr_expectation(spec, current, TRUE))
  }
  expectation <- .mvr_expectation(spec, params, TRUE)
  scores <- .mvr_unit_scores(spec, params, expectation)
  held <- .mvr_held(spec, params, theta, expectation$tau)
  free <- !held
  spread <- sqrt(colSums(scores^2))
  information <- .inference_score_information(
    function(point) colSums(score_at(point)), theta, 1e-3, scheme = "central",
    h_rule = "scaled", scale = 1 / spread)
  dimnames(information) <- list(names(theta), names(theta))
  out <- list(theta = theta, scores = scores, held = held, information = information,
              suspect = FALSE, singular = NA, direction = numeric(length(theta)))
  if (!any(free) || any(!is.finite(information[free, free]))) return(out)
  # A coordinate without curvature of its own takes the largest scale.
  curvature <- abs(diag(information)[free])
  curvature[curvature <= 1e-12 * max(curvature)] <- max(curvature)
  if (max(curvature) <= 0) return(out)
  scale <- 1 / sqrt(curvature)
  decomposition <- eigen(information[free, free, drop = FALSE] * tcrossprod(scale),
                         symmetric = TRUE)
  lowest <- which.min(decomposition$values)
  largest <- max(abs(decomposition$values))
  # Central differences of the score with a step of a thousandth of a
  # standard error leave an eigenvalue uncertain to about 1e-6 of the largest.
  out$suspect <- decomposition$values[[lowest]] < -1e-5 * largest
  out$singular <- decomposition$values[[lowest]] <= 1e-6 * largest
  out$direction[free] <- decomposition$vectors[, lowest] * scale
  out
}

#' Leave a saddle along its direction of ascent
#'
#' Points on both sides of the saddle along the direction, at step lengths
#' halving from four units of the scores' spread; the best of them, if the
#' likelihood there is higher than at the saddle, is finished by quasi-Newton
#' on the full likelihood.
#' @param spec The specification.
#' @param params The parameters at the saddle.
#' @param direction `.mvr_curvature()$direction`.
#' @param max_iter,tol As in `.mvr_finish()`.
#' @return `NULL` when no point along the direction has a higher likelihood
#'   (the curvature was the differences' error); otherwise a list with
#'   `params`, `degenerate` and `gain`, the rise of the log likelihood.
#' @noRd
.mvr_escape <- function(spec, params, direction, max_iter, tol) {
  theta <- .mvr_pack(spec, params)
  bounds <- .mvr_bounds(spec, params)
  value_at <- function(point) {
    reached <- .mvr_expectation(spec, .mvr_unpack(spec, point, params))$log_likelihood
    if (is.finite(reached)) reached else -Inf
  }
  base <- value_at(theta)
  lengths <- as.vector(outer(c(1, -1), 2^(2:-12)))
  candidates <- lapply(lengths, function(length) {
    pmin(pmax(theta + length * direction, bounds$lower), bounds$upper)
  })
  reached <- vapply(candidates, value_at, numeric(1))
  best <- which.max(reached)
  if (reached[[best]] <= base + 1e-9 * max(1, abs(base))) return(NULL)
  finished <- .mvr_finish(spec, .mvr_unpack(spec, candidates[[best]], params), max_iter,
                          tol, initialize = FALSE)
  list(params = finished$params,
       degenerate = .mvr_degenerate(spec, finished$params, finished$expectation),
       gain = finished$expectation$log_likelihood - base)
}

#' Take the selected start to a maximum, in its reported class order
#'
#' Newton steps, then the curvature there. Where the likelihood curves
#' upwards the point is a saddle (two classes on one set of estimates are
#' the usual one): the search restarts along the direction of ascent, at most
#' three times. A saddle it cannot leave (the ascent ends in a degenerate
#' solution, or the restarts run out) is reported as not converged.
#' @param spec The specification.
#' @param params The parameters of the selected start.
#' @param converged Whether the start converged.
#' @param max_iter,tol As in `.mvr_finish()`.
#' @param keep_order Whether the classes keep the order of the start (a fit
#'   started from given estimates) and are not put in the reported order.
#' @return A list with `params`, `converged`, `saddle` (whether the reported
#'   point is one), `escapes` (restarts taken) and `curvature`
#'   (`.mvr_curvature()` at the reported point).
#' @noRd
.mvr_settle <- function(spec, params, converged, max_iter, tol, keep_order = FALSE) {
  max_escapes <- 3L
  saddle <- FALSE
  escapes <- 0L
  # A genuine loop: each round starts where the last restart ended.
  for (round in seq_len(max_escapes + 1L)) {
    if (converged) params <- .mvr_newton(spec, params)$params
    if (!keep_order) params <- .mvr_canonical(spec, params)
    curvature <- .mvr_curvature(spec, params)
    if (!converged || !curvature$suspect) break
    escaped <- .mvr_escape(spec, params, curvature$direction, max_iter, tol)
    if (is.null(escaped)) break
    saddle <- escaped$degenerate || round > max_escapes
    if (saddle) break
    params <- escaped$params
    escapes <- escapes + 1L
  }
  list(params = params, converged = converged && !saddle, saddle = saddle,
       escapes = escapes, curvature = curvature)
}

#' Whether the model is identified at the estimate
#'
#' Two signs together. The observed information has an eigenvalue that is
#' zero within the error of its differences (`.mvr_curvature()$singular`):
#' the likelihood has no curvature along some direction. And the unit
#' scores, each column scaled to unit length, have rank below the number of
#' free coordinates: no unit's likelihood changes to first order along some
#' direction (five parameters of two Bernoulli outcomes in two classes have
#' four distinct rows of scores). Either alone has other causes, a weakly
#' but honestly estimated parameter for the first and tied data for the
#' second; a direction the data cannot estimate shows both.
#' @param curvature `.mvr_curvature()` at the estimate.
#' @return `TRUE`, `FALSE`, or `NA` when the information is not available;
#'   `FALSE` with attribute `"involved"`, the coordinates of the directions
#'   without first-order change.
#' @noRd
.mvr_locally_identified <- function(curvature) {
  free <- which(!curvature$held)
  if (length(free) == 0L) return(TRUE)
  if (is.na(curvature$singular)) return(NA)
  if (!curvature$singular) return(TRUE)
  scores <- curvature$scores[, free, drop = FALSE]
  if (any(!is.finite(scores))) return(NA)
  spread <- sqrt(colSums(scores^2))
  flat <- spread <= 1e-10 * max(spread, .Machine$double.xmin)
  spread[flat] <- 1
  decomposition <- eigen(crossprod(sweep(scores, 2L, spread, "/")), symmetric = TRUE)
  deficient <- decomposition$values <= 1e-14 * max(decomposition$values, 1)
  if (!any(deficient)) return(TRUE)
  involved <- rowSums(abs(decomposition$vectors[, deficient, drop = FALSE]) > 1e-4) > 0
  structure(FALSE, involved = colnames(scores)[involved | flat])
}

#' A replicate start of a regression with several outcomes: the full-sample
#' estimates
#'
#' The model is fitted in the data's own coordinates, so the fit's estimates
#' are a point of the replicate's model as they are. Without a block they
#' are continued by EM; with one, by the quasi-Newton search on the full
#' likelihood, the block's covariance parameters kept.
#' @param spec The replicate's specification.
#' @param simple The same without its block (`.mvr_independent()`).
#' @param max_iter,tol As in `.mvr_fit()`.
#' @return One completed start as `.mvr_fit()` has them, or `NULL`: outside
#'   a replicate's fit, for a specification whose parameters are not the
#'   fit's, and where the start from the estimates fails or degenerates; the
#'   replicate then has the starts of the fit.
#' @noRd
.mvr_replicate_start <- function(spec, simple, max_iter, tol) {
  fit <- .latents_replicate_warm("latents_multivariate_regression")
  if (is.null(fit) || is.null(fit$params)) return(NULL)
  result <- tryCatch({
    stopifnot(identical(spec$n_classes, fit$spec$n_classes),
              identical(is.null(spec$block), is.null(fit$spec$block)),
              identical(names(.mvr_pack(spec, fit$params)),
                        names(.mvr_pack(fit$spec, fit$params))))
    if (is.null(spec$block)) .mvr_em(simple, fit$params, max_iter, tol) else {
      finished <- .mvr_finish(spec, fit$params, max_iter, tol, initialize = FALSE)
      c(finished[c("params", "expectation", "converged")],
        list(iterations = 0L,
             degenerate = .mvr_degenerate(spec, finished$params, finished$expectation)))
    }
  }, error = \(condition) NULL)
  if (is.null(result) || isTRUE(result$degenerate) ||
      !is.finite(result$expectation$log_likelihood)) return(NULL)
  result$kind <- "estimates"
  result$stage <- "completed"
  .latents_replicate_taken()
  result
}

#' Run the starts and select one
#'
#' One k-means partition of the units' features (search `"informed"`) or a
#' random partition, `n_starts` random partitions and, under `"informed"`,
#' half as many k-means partitions of the features with noise. Every start
#' runs up to 50 EM iterations under conditional independence; the better
#' half (at least two) continue to convergence, and with a Gaussian block
#' each of those is finished on the full likelihood.
#' @param spec The specification.
#' @param n_starts,max_iter,tol,select_start,search As in
#'   `mixture_regression()`.
#' @return A `latents_multivariate_regression` fit, without its inference.
#' @noRd
.mvr_fit <- function(spec, n_starts, max_iter, tol, select_start, search) {
  simple <- .mvr_independent(spec)
  k <- spec$n_classes
  units <- spec$n_units
  random_labels <- function() sample(rep_len(seq_len(k), units))
  informed <- identical(search, "informed") && k > 1L
  features <- if (informed) .mvr_features(spec)
  informed <- informed && ncol(features) > 0L
  first <- if (informed) {
    list(labels = .multilpa_start_kmeans(features, k)$cluster, kind = "informed")
  } else list(labels = random_labels(), kind = "random")
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R).
  warm <- .mvr_replicate_start(spec, simple, max_iter, tol)
  launches <- if (!is.null(warm)) list() else c(list(first), if (k > 1L) c(
    lapply(seq_len(n_starts), function(start) list(labels = random_labels(), kind = "random")),
    if (informed) .mixture_side_stream(lapply(
      seq_len(.mixture_informed_count(n_starts)), function(start) {
        list(labels = .mixture_informed_labels(features, k), kind = "informed")
      }))))
  screening <- min(max_iter, 50L)
  null <- .mvr_null_params(simple)
  screened <- lapply(launches, function(launch) {
    seed <- list(tau = .mixture_soften(launch$labels, k))
    result <- .mvr_em(simple, .mvr_maximization(simple, null, seed), screening, tol)
    result$kind <- launch$kind
    result$stage <- "screened"
    result
  })
  screened_value <- vapply(screened, function(r) r$expectation$log_likelihood, numeric(1))
  screened_value[!is.finite(screened_value)] <- -Inf
  # A degenerate start is set aside before the finalists are ranked: its
  # likelihood (unbounded as a variance collapses) would take the place of a
  # start that can be completed.
  screened_value[vapply(screened, `[[`, logical(1), "degenerate")] <- -Inf
  finalists <- utils::head(order(-screened_value),
                           max(2L, ceiling(length(screened) / 2)))
  results <- if (!is.null(warm)) list(warm) else lapply(seq_along(screened), function(start) {
    result <- screened[[start]]
    if (!start %in% finalists || result$degenerate) return(result)
    if (!result$converged && max_iter > screening) {
      continued <- .mvr_em(simple, result$params, max_iter - screening, tol)
      continued$iterations <- continued$iterations + result$iterations
      continued$kind <- result$kind
      result <- continued
    }
    result$stage <- "completed"
    if (!is.null(spec$block) && !result$degenerate) {
      finished <- .mvr_finish(spec, result$params, max_iter, tol)
      result[c("params", "expectation", "converged")] <-
        finished[c("params", "expectation", "converged")]
      result$degenerate <- .mvr_degenerate(spec, result$params, result$expectation)
    }
    result
  })
  log_likelihood <- vapply(results, function(r) r$expectation$log_likelihood, numeric(1))
  converged <- vapply(results, `[[`, logical(1), "converged")
  degenerate <- vapply(results, `[[`, logical(1), "degenerate")
  completed <- vapply(results, function(r) identical(r$stage, "completed"), logical(1))
  usable <- is.finite(log_likelihood) & !degenerate & completed
  if (!any(usable)) {
    stop(errorCondition(sprintf(paste(
      "Every one of the %d starts degenerated: a class emptied, a residual",
      "variance collapsed or the residual covariance matrix became singular.",
      "Fewer classes, more starts, a larger `min_variance` or a model without the",
      "residual covariance may help."), length(results)),
      class = "latents_no_valid_start", call = NULL))
  }
  if (any(degenerate)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d starts degenerated (an emptied class, a collapsed variance or a",
      "singular residual covariance matrix) and were set aside."), sum(degenerate),
      length(results)),
      class = "latents_degenerate_start", call = NULL))
  }
  candidates <- if (identical(select_start, "converged") && any(usable & converged)) {
    usable & converged
  } else usable
  best <- which(candidates)[which.max(log_likelihood[candidates])]
  chosen <- results[[best]]
  if (!chosen$converged) {
    warning(warningCondition(paste(
      "The reported start did not converge within `max_iter`; raise `max_iter`",
      "or check the starts table."), class = "latents_unconverged", call = NULL))
  }
  if (is.null(spec$block) && chosen$converged) {
    # EM stops on the change of the likelihood; the reported start is taken
    # to the maximum itself, where the scores are zero.
    polished <- .mvr_finish(spec, chosen$params, max_iter, tol)
    if (!.mvr_degenerate(spec, polished$params, polished$expectation)) {
      chosen[c("params", "expectation")] <- polished[c("params", "expectation")]
      log_likelihood[best] <- polished$expectation$log_likelihood
    }
  }
  tolerance <- .latents_replication_tolerance(spec$n_observations)
  # Newton steps to the maximum, a look at the curvature there, and the
  # classes in their reported order (decreasing size, then the estimates).
  # A fit started from estimates keeps the order of their classes.
  settled <- .mvr_settle(spec, chosen$params, chosen$converged, max_iter, tol,
                         keep_order = !is.null(warm))
  params <- settled$params
  expectation <- .mvr_expectation(spec, params)
  log_likelihood[best] <- expectation$log_likelihood
  if (settled$saddle) {
    warning(warningCondition(paste(
      "The reported estimate is a saddle point of the likelihood, not a maximum:",
      "the likelihood rises along a direction that ends in a degenerate solution",
      "(or the restarts ran out). The fit is reported as not converged; other",
      "starts (`n_starts`, `seed`) or fewer classes may reach a maximum."),
      class = "latents_unconverged", call = NULL))
  }
  theta <- settled$curvature$theta
  separated <- .mvr_separated(spec, params, theta, expectation$tau)
  boundary <- .mvr_boundary(spec, params, theta, expectation$tau)
  layout <- .mvr_layout(spec, params)
  if (any(boundary & layout$kind == "block" & startsWith(layout$local, "random_cholesky."))) {
    warning(warningCondition(paste(
      "A random effect's variance is at its floor, or the random effects'",
      "covariance matrix is singular: a boundary estimate. Its standard errors",
      "are not available; a simpler `random` may describe the data."),
      class = "latents_random_boundary", call = NULL))
  }
  if (any(separated)) {
    warning(warningCondition(sprintf(paste(
      "A fitted probability or count mean of a class is at zero or one (%s): the",
      "class's outcomes there are all alike, so its coefficients run off to",
      "infinity (separation). They are a boundary estimate: no standard error or",
      "Wald test is reported for them."),
      paste(unique(sub("\\.coefficient\\..*$|\\.(log_)?threshold.*$", "",
                       names(theta)[separated])), collapse = ", ")),
      class = "latents_separation", call = NULL))
  }
  identified <- .mvr_locally_identified(settled$curvature)
  if (isFALSE(identified)) {
    warning(warningCondition(sprintf(paste(
      "The model is not identified at the estimate: no unit's likelihood changes",
      "along some direction of the parameters (%s). The estimates of those",
      "parameters are arbitrary and no standard error is reported; use fewer",
      "classes or a model with fewer parameters."),
      paste(utils::head(attr(identified, "involved"), 6L), collapse = ", ")),
      class = "latents_unidentified", call = NULL))
  }
  starts <- data.frame(
    start = seq_along(results), kind = vapply(results, `[[`, character(1), "kind"),
    log_likelihood = log_likelihood, converged = converged,
    iterations = vapply(results, function(r) as.integer(r$iterations), integer(1)),
    stage = vapply(results, `[[`, character(1), "stage"),
    degenerate = degenerate, selected = seq_along(results) == best)
  structure(list(
    spec = spec, params = params, expectation = expectation,
    log_likelihood = expectation$log_likelihood, n_parameters = length(theta),
    converged = settled$converged, iterations = as.integer(chosen$iterations),
    starts = starts,
    n_best_replicated = sum(usable & abs(log_likelihood - log_likelihood[best]) <=
                              tolerance),
    replication_tolerance = tolerance, boundary = any(boundary | separated),
    separation = any(separated), saddle = settled$saddle,
    identified = as.logical(identified),
    # The information at the estimate, for the covariance of the estimates.
    curvature = settled$curvature[c("theta", "information")]),
    class = "latents_multivariate_regression")
}

#' Relabel the classes of every part of the model
#' @param spec The specification.
#' @param params The parameter list.
#' @param class_order New order of the classes (old indices).
#' @return The relabelled parameter list.
#' @noRd
.mvr_permute <- function(spec, params, class_order) {
  params$outcomes <- stats::setNames(lapply(spec$outcome_names, function(name) {
    .mixture_permute(spec$outcomes[[name]], params$outcomes[[name]], class_order)
  }), spec$outcome_names)
  if (!is.null(params$block)) {
    params$block <- lapply(params$block, function(matrices) matrices[class_order])
  }
  params$gamma <- .latents_rebase_logits(params$gamma, class_order, "first")
  params
}

#' Packed coordinates held on a bound
#'
#' The single-outcome engine's boundary coordinates of each outcome (a
#' dispersion at the Poisson limit, an inflation logit on its bound, an
#' ordinal threshold gap at zero), the count part of a zero-inflated class
#' that holds less than one positive count under the joint posteriors (the
#' posteriors of the whole model, not of the count outcome alone), and the
#' block's factor diagonals and residual standard deviations on their floors.
#' @param spec The specification.
#' @param params The parameter list.
#' @param theta The packed vector.
#' @param tau The units' joint posteriors; computed when `NULL`.
#' @return A logical vector over `theta`.
#' @noRd
.mvr_boundary <- function(spec, params, theta, tau = NULL) {
  layout <- .mvr_layout(spec, params)
  held <- rep(FALSE, length(theta))
  tau <- tau %||% .mvr_expectation(spec, params)$tau
  per_outcome <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    at <- .mvr_outcome_at(layout, name)
    local <- stats::setNames(theta[at], layout$local[at])
    on_bound <- .mixture_boundary_coordinates(outcome, local, NULL)
    if (.mixture_zero_inflated(outcome$family)) {
      positive <- colSums(tau[outcome$unit_index, , drop = FALSE] * (outcome$y > 0))
      unsupported <- which(positive < 1)
      if (length(unsupported) > 0L) {
        on_bound <- on_bound | grepl(sprintf(
          "^(coefficient|log_dispersion|logit_inflation)\\.class_(%s)(\\.|$)",
          paste(unsupported, collapse = "|")), names(local))
      }
    }
    list(at = at, held = on_bound)
  })
  held <- Reduce(function(flags, piece) {
    flags[piece$at] <- piece$held
    flags
  }, per_outcome, held)
  if (!is.null(spec$block)) {
    at <- which(layout$kind == "block")
    held[at] <- theta[at] <= .mtraj_lower(spec$block) + 1e-6
  }
  held
}

#' The change of the log likelihood below which a category is empty
#'
#' A hundredth of a log-likelihood unit, the size below which no information
#' criterion or likelihood ratio moves in its second decimal
#' (`.gi_quadrature_tolerance()`), and the expected count below which the
#' categorical block of the cluster random-effect engine calls a category
#' empty (R/multilevel-random.R).
#' @noRd
.mvr_empty_gain <- function() 1e-2

#' Classes in which a value of a discrete outcome is empty
#'
#' A class that never takes a category (a binary outcome's 0 or 1, an
#' ordinal or nominal category, a count above zero) has a parameter without
#' a finite maximum: the likelihood rises ever more slowly as the category's
#' probability goes to zero, and the search stops where its own tolerance is
#' met, at a logit of 14 as readily as at 30. Whether the category is empty
#' is therefore decided by what the likelihood could still gain or lose, not
#' by where the search stopped. With t_ik the posterior of unit i in class k
#' and p_rkc the probability of category c on row r of the class,
#'
#' * emptying the category raises the log likelihood by at most its expected
#'   count in the class, e_kc = sum_r t_(i(r))k p_rkc (the other categories
#'   gain -log(1 - p) <= p + ... per row), and
#' * it lowers the log likelihood by -sum log(1 - t_ik) over the units seen
#'   in the category, their posterior count o_kc = sum t_ik to first order.
#'
#' The category is empty in the class when both are below
#' `.mvr_empty_gain()`: the log likelihood with the category emptied is
#' within that of the maximum, so no estimate of the probability other than
#' zero is supported. At a stationary point the two counts are equal; an
#' interior estimate held up by a unit of small posterior weight has both
#' above the bound once that weight is. A class holding less than one unit
#' is not judged (it is empty altogether, another defect). For a count
#' outcome the "category" is a count above zero and the expected count the
#' class's mean (Poisson: -log f(0) = mu; negative binomial: at most mu).
#' @param outcome The specification of one outcome, with `unit_index`.
#' @param params Its parameter list.
#' @param tau Units-by-classes posteriors, the units those of `unit_index`.
#' @return One logical per class.
#' @noRd
.mvr_empty_classes <- function(outcome, params, tau) {
  n_classes <- ncol(tau)
  none <- rep(FALSE, n_classes)
  counted <- c("binomial", "ordinal", "nominal", "poisson", "negative_binomial")
  if (!outcome$family %in% counted || outcome$n == 0L) return(none)
  y <- outcome$y
  link <- .mixture_link(outcome)
  nominal <- identical(outcome$family, "nominal")
  eta <- if (!nominal) matrix(.mixture_linear_predictors(outcome, params), outcome$n)
  categories <- if (outcome$family %in% c("ordinal", "nominal")) seq_len(outcome$n_categories)
  # Rows by categories: whether the row shows the category.
  seen <- switch(outcome$family,
    binomial = cbind(outcome$trials - y > 0, y > 0),
    poisson = , negative_binomial = cbind(y > 0),
    outer(as.integer(y), categories, `==`))
  # Rows by categories: the expected count of the category on the row.
  expected <- function(class) {
    switch(outcome$family,
      binomial = {
        success <- as.vector(.mixture_inverse_link(eta[, class], link))
        outcome$trials * cbind(1 - success, success)
      },
      poisson = , negative_binomial = cbind(exp(eta[, class])),
      ordinal = .ordinal_probabilities(eta[, class], params$thresholds[, class], link),
      nominal = .nominal_class_probabilities(outcome, params)[[class]])
  }
  bound <- .mvr_empty_gain()
  vapply(seq_len(n_classes), function(class) {
    if (sum(tau[, class]) < 1) return(FALSE)
    weight <- tau[outcome$unit_index, class]
    expected_count <- colSums(weight * expected(class))
    seen_count <- vapply(seq_len(ncol(seen)), function(category) {
      sum(tau[unique(outcome$unit_index[seen[, category]]), class])
    }, numeric(1))
    any(expected_count < bound & seen_count < bound)
  }, logical(1))
}

#' Packed coordinates of a class whose outcome separates
#'
#' A class in which a binary outcome is always one value (or a count always
#' zero, or an ordinal or nominal category never or always taken) has a
#' linear predictor that runs off: the likelihood is flat in it and the
#' estimate is wherever the search stopped. It is found in two ways: a
#' category that is empty in the class by what the likelihood could still
#' gain (`.mvr_empty_classes()`), whatever the size of the estimate; and, as
#' in the single-outcome engine, a linear predictor beyond
#' `.mixture_extreme_predictor()` (30 on the logit and log scales) on every
#' row, or for an ordinal outcome a threshold that far from every row (a
#' regression separated along a covariate, no category empty). The class's
#' own coefficients (and thresholds) of that outcome are then held: a
#' boundary estimate.
#' @param spec The specification.
#' @param params The parameter list.
#' @param theta The packed vector.
#' @param tau The units' joint posteriors; computed when `NULL`. The rows
#'   read for a class are those of the units it is the likeliest class of.
#' @return A logical vector over `theta`.
#' @noRd
.mvr_separated <- function(spec, params, theta, tau = NULL) {
  layout <- .mvr_layout(spec, params)
  held <- rep(FALSE, length(theta))
  tau <- tau %||% .mvr_expectation(spec, params)$tau
  per_outcome <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    at <- .mvr_outcome_at(layout, name)
    off <- .mvr_separated_classes(outcome, params$outcomes[[name]], tau)
    if (!any(off)) return(list(at = at, held = rep(FALSE, length(at))))
    list(at = at, held = grepl(sprintf(
      "^(coefficient|threshold|log_threshold_gap)\\.class_(%s)(\\.|$)",
      paste(which(off), collapse = "|")), layout$local[at]))
  })
  Reduce(function(flags, piece) {
    flags[piece$at] <- piece$held
    flags
  }, per_outcome, held)
}

#' The classes in which one outcome separates
#'
#' The two signs of `.mvr_separated()` for one outcome: an empty category,
#' or a linear predictor (an ordinal threshold) beyond the bound on the rows
#' of the units the class is the likeliest of.
#' @param outcome The specification of the outcome, with `unit_index`.
#' @param own Its parameter list.
#' @param tau Units-by-classes posteriors.
#' @return One logical per class.
#' @noRd
.mvr_separated_classes <- function(outcome, own, tau) {
  n_classes <- ncol(tau)
  if (.mixture_normal(outcome$family) || outcome$n == 0L) return(rep(FALSE, n_classes))
  likeliest <- max.col(tau, ties.method = "first")
  extreme <- .mixture_extreme_predictor(.mixture_link(outcome))
  eta <- if (identical(outcome$family, "nominal")) {
    vapply(.nominal_linear_predictors(outcome, own), function(one) {
      apply(abs(matrix(one, outcome$n)), 1L, max)
    }, numeric(outcome$n))
  } else abs(.mixture_linear_predictors(outcome, own))
  eta <- matrix(eta, outcome$n, n_classes)
  of_class <- likeliest[outcome$unit_index]
  off <- vapply(seq_len(n_classes), function(class) {
    any(eta[of_class == class, class] > extreme)
  }, logical(1))
  if (identical(outcome$family, "ordinal")) {
    thresholds <- matrix(own$thresholds, ncol = n_classes)
    linear <- .mixture_linear_predictors(outcome, own)
    off <- off | vapply(seq_len(n_classes), function(class) {
      rows <- of_class == class
      any(rows) && any(vapply(thresholds[, class], function(threshold) {
        min(abs(threshold - linear[rows, class])) > extreme
      }, logical(1)))
    }, logical(1))
  }
  off | .mvr_empty_classes(outcome, own, tau)
}

#' Packed coordinates without Wald inference: on a bound, or separated
#' @inheritParams .mvr_boundary
#' @return A logical vector over `theta`.
#' @noRd
.mvr_held <- function(spec, params, theta, tau = NULL) {
  tau <- tau %||% .mvr_expectation(spec, params)$tau
  .mvr_boundary(spec, params, theta, tau) | .mvr_separated(spec, params, theta, tau)
}

#' Covariance of the packed estimates
#'
#' The observed information is the numerical Jacobian of the total analytic
#' score, each coordinate stepped by a thousandth of its standard-error
#' scale; `"robust"` is the sandwich over the independent units (the units of
#' the mixture, or the groups of `id` when every row has its own class),
#' `"opg"` the outer product of the unit scores. A coordinate on a bound or
#' of a separated class is held: it has no standard error and the others are
#' conditional on it. A model that is not identified at the estimate
#' (`.mvr_locally_identified()`) has no covariance at all.
#'
#' @param fit A `latents_multivariate_regression` fit.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list with `theta`, `vcov`, `vcov_type`, `information`,
#'   `score_norm`, `held` and `clustered_on` (`id` when the sandwich sums the
#'   scores within its groups, `NA` otherwise).
#' @noRd
.mvr_inference <- function(fit, vcov_type = c("observed", "robust", "opg")) {
  vcov_type <- .latents_match_formal(vcov_type)
  spec <- fit$spec
  params <- fit$params
  theta <- .mvr_pack(spec, params)
  score_at <- function(point) {
    current <- .mvr_unpack(spec, point, params)
    .mvr_unit_scores(spec, current, .mvr_expectation(spec, current, TRUE))
  }
  scores <- score_at(theta)
  held <- .mvr_held(spec, params, theta, fit$expectation$tau)
  free <- !held
  cached <- fit$curvature
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    if (!is.null(cached) && identical(unname(cached$theta), unname(theta))) {
      cached$information
    } else .inference_score_information(function(point) colSums(score_at(point)), theta,
                                        1e-3, scheme = "central", h_rule = "scaled",
                                        scale = 1 / sqrt(colSums(scores^2)))
  dimnames(information) <- list(names(theta), names(theta))
  clustered <- identical(vcov_type, "robust") && !is.null(spec$cluster_index)
  independent <- if (clustered) rowsum(scores, spec$cluster_index, reorder = TRUE) else scores
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(nrow(independent), sum(free),
                               "A robust regression covariance",
                               unit = if (clustered) sprintf("groups of `%s`", spec$id) else
                                 "independent units")
    .inference_require_rank(independent[, free, drop = FALSE], paste(
      "The unit scores are rank deficient; robust inference is unavailable."))
  }
  vcov <- matrix(NA_real_, length(theta), length(theta),
                 dimnames = list(names(theta), names(theta)))
  if (!isFALSE(fit$identified)) {
    inverse <- .mixture_invert(information[free, free, drop = FALSE])
    vcov[free, free] <- if (identical(vcov_type, "robust")) {
      .inference_sandwich(inverse, crossprod(independent[, free, drop = FALSE]),
                          nrow(independent))
    } else inverse
    vcov[free, free] <- (vcov[free, free] + t(vcov[free, free])) / 2
  }
  list(theta = theta, vcov = vcov, vcov_type = vcov_type, information = information,
       score_norm = max(abs(colSums(scores[, free, drop = FALSE]))),
       held = stats::setNames(held, names(theta)),
       clustered_on = if (clustered) spec$id else NA_character_)
}

#' Multivariate outcomes and parallel-process mixtures
#'
#' @description
#' Calling [mixture_regression()] with a list of formulas fits one set of
#' latent classes to several dependent variables at once. Each outcome keeps
#' its own formula, family, and class-specific or class-invariant coefficients.
#' For example, a researcher might group students by their trajectories of test
#' scores and questions asked across weeks. With repeated measures (`id` and
#' `class_level = "group"`) and a time predictor, the classes represent sets of
#' trajectories, one per outcome. This covers the group-based multi-trajectory
#' model of Nagin, Jones, Passos, and Tremblay (2018), and the parallel-process
#' growth mixture model when random effects are included.
#'
#' @section When to use it:
#' Use this setup when your research question asks whether people or groups
#' share unobserved profiles across several outcomes at once. It fits both
#' longitudinal trajectories and distal outcomes measured once per person.
#' Unlike a single-outcome model, it links the outcomes through shared latent
#' classes, covariances of random effects, residual covariances, or a second
#' class variable regressed on the first.
#'
#' @section How to ask for it:
#' ```
#' fit <- mixture_regression(list(score ~ week, questions ~ week),
#'                           data = study_hours, n_classes = 2,
#'                           family = c("gaussian", "poisson"), id = "student",
#'                           class_level = "group", n_starts = 2, seed = 1)
#' ```
#'
#' * `formula`: Supply a list of two-sided formulas, one per outcome. By
#'   default, the response variables name the outcomes in every table.
#' * `family`, `variance`, `thresholds`, `inflation`, `censoring`, `link`:
#'   Supply one value for every outcome that accepts the option, one value per
#'   outcome in order, or a vector named by outcome such as
#'   `family = c(questions = "poisson")`. Unmentioned outcomes keep their
#'   default.
#' * `common`, `random`, `inflation_covariates`: Supply variable names or a
#'   one-sided formula applied to every eligible outcome, a list in outcome
#'   order, or a list named by outcome such as `common = list(maths = ~ age)`.
#'   `random` applies to Gaussian outcomes, with `NULL` in the list for none,
#'   and `inflation_covariates` to zero-inflated outcomes.
#' * `residual_covariance`: Choose `"none"` (default), `"equal"` for one shared
#'   Gaussian residual covariance matrix across classes, or `"varying"` for one
#'   per class.
#' * `random_covariance` and `random_diagonal`: Control Gaussian random-effect
#'   covariance structures (`"varying"` or `"equal"`) as in single-outcome
#'   fits.
#' * `random_cross_covariance`: Set `FALSE` (default) to keep random effects
#'   uncorrelated across outcomes, or `TRUE` to let them covary.
#' * `residual_time`: Names the occasion variable for `variance = "occasion"`
#'   or `"occasion_by_class"` on Gaussian outcomes with random effects.
#' * `n_classes`: Supply one count for shared classes, or two counts (such as
#'   `n_classes = c(3, 2)`) for sequential classes where the second regresses
#'   on the first.
#' * `membership`, `id`, `class_level`, `n_starts`, `seed`, `missing`,
#'   `select_start`, `vcov_type`: Follow single-outcome rules; with one class
#'   per row, `id` groups scores for robust standard errors.
#'
#' @section Reading the result:
#' Start with [get_results()] to inspect the main tables. The `coefficients`
#' table (also via `as.data.frame(fit)`) lists one row per outcome, class, and
#' term with the estimate, standard error, confidence limits, and p-value. Use
#' `classes`, `residual`, and `random` to read class sizes, residual standard
#' deviations, dispersions, precisions of a beta outcome, and residual
#' covariances and correlations, and the variances, covariances, and
#' correlations of the random effects by outcome and term.
#'
#' For distal outcomes with formula `~ 1` in binary (one trial), ordinal, or
#' nominal form, check `probabilities`, `probability_differences`, and
#' `probability_tests`. In sequential-process fits with two class counts, check
#' `transitions` for the probability of each class of the second outcome, `to`,
#' given the class of the first, `from`. Use `assignments`, with one row per
#' unit, for classifications and `trajectories` for predicted curves over time.
#'
#' @section Requirements:
#' Each outcome must have a two-sided formula in a list. When an option has
#' values per outcome, names must be all present or all absent, each outcome
#' may appear once, and values for inapplicable outcomes are not accepted.
#'
#' A unit must have at least one informative response, or fitting drops it from
#' the fit, `nobs()`, information criteria, and assignments. A once-measured
#' outcome must not vary within a person. Sampling weights, group classes,
#' known classes (`invariance`), coefficient constraints, correlated residuals
#' over time, and `acceleration` are not available with several outcomes.
#'
#' @section Technical details:
#' ## The model
#'
#' Conditional on the latent class, the outcomes are independent. The
#' likelihood is `L = prod_u sum_k pi_uk prod_j prod_(i in u) f_jk(y_ij)`. Here
#' `u` is a unit, `pi_uk` is the multinomial logit of `membership`, and `f_jk`
#' is the density of outcome `j` in class `k` under any family of
#' [mixture_regression()]. A unit is a row, or the rows of one `id` under
#' `class_level = "group"`.
#'
#' ## Missing data
#'
#' A row missing an outcome or one of its predictors is omitted from that
#' outcome only (`missing = "omit"`). Outcomes can therefore be measured on
#' different occasions, and an outcome can appear on few rows as long as those
#' rows can carry its own coefficients.
#'
#' A unit with no informative response is dropped from the fit, including
#' `nobs()`, information criteria, and assignments. This is a unit with every
#' outcome missing, or a binomial outcome with zero trials.
#'
#' ## Outcomes measured once
#'
#' A once-measured (distal) outcome can appear on one row per person or
#' repeated unchanged across a person's rows. With formula `u ~ 1` and no
#' `common` or `random` of its own, rows that agree within every `id` unit
#' under `class_level = "group"` count as one observation per unit. If rows
#' differ within a unit, they are treated as independent repeated measures
#' given the class, so a once-measured outcome must not vary within a person.
#'
#' ## Relating Gaussian outcomes
#'
#' Gaussian outcomes can be linked beyond conditional independence, through
#' their residuals and through their random effects.
#'
#' `residual_covariance = "none"`, the default, keeps residuals independent.
#' `"equal"` estimates one covariance matrix for the Gaussian residuals of a
#' row, shared across classes, which is Mplus's default for `y1 WITH y2`.
#' `"varying"` estimates one matrix per class. Residual variances then belong
#' to that matrix, so `variance` follows it.
#'
#' `random` sets random effects for Gaussian outcomes. Each outcome keeps its
#' own random effects, and `random_covariance` (`"varying"` or `"equal"`) and
#' `random_diagonal` work as for one outcome.
#'
#' `random_cross_covariance = FALSE`, the default, leaves random effects of
#' different outcomes uncorrelated, as in `lcmm::mpjlcmm()`. `TRUE` lets them
#' covary freely, as the growth factors of Mplus's parallel-process model do by
#' default.
#'
#' For person `i` in class `k`, stacked Gaussian outcomes are normal with mean
#' `X_i beta_k` and covariance `Z_i G_k Z_i' + R_ik`. Here `Z_i` places the
#' outcomes' random-effect designs side by side, `G_k` is the covariance matrix
#' of all random effects, and `R_ik` is the residual covariance. Random effects
#' for non-Gaussian outcomes are not available with several outcomes.
#'
#' ## Residual variances by occasion
#'
#' For a Gaussian outcome with `random`, `variance = "occasion"` estimates one
#' residual variance per occasion shared across classes, which is Mplus's
#' default for a growth model. `"occasion_by_class"` estimates one per occasion
#' and class.
#'
#' Occasions are the distinct values of `residual_time`, by default the
#' outcome's first numeric random term or predictor. Each must be observed on
#' at least one tenth of the units and on at least two. Occasion variances
#' cannot be combined with `residual_covariance`.
#'
#' ## Distal outcomes in a growth mixture
#'
#' A distal outcome measured once per person can be estimated in one step
#' alongside a trajectory using `u ~ 1` and `family = "binomial"`, `"ordinal"`,
#' or `"nominal"`. With a Gaussian trajectory and `random`, the classes reflect
#' the trajectory and the distal outcome together, whereas [three_step()] keeps
#' the classes of the trajectory alone. This is the model of Mplus User's Guide
#' example 8.6, as in:
#'
#' ```
#' mixture_regression(list(y = y ~ time, u = u ~ 1),
#'                    family = c("gaussian", "binomial"),
#'                    random = list(y = ~ time), variance = c(y = "occasion"),
#'                    id = , class_level = "group", missing = "omit")
#' ```
#'
#' For binary (one trial), ordinal (class-specific thresholds), or nominal
#' outcomes with formula `~ 1`, [get_results()] adds three tables:
#'
#' * `probabilities`: Gives one row per outcome, class, and category with the
#'   probability (`estimate`), delta-method standard error, and a logit-scale
#'   interval.
#' * `probability_differences`: Gives one row per outcome, class pair (`class`
#'   minus `reference_class`), and category with the difference, standard
#'   error, Wald test, and interval. `p_adjusted` is the Benjamini-Hochberg
#'   p-value across the table. `odds_ratio` comes with `odds_ratio_std_error`
#'   and the log-scale bounds `odds_ratio_low` and `odds_ratio_high`. `odds`
#'   indicates the category against the others, or for ordinal outcomes the
#'   category or higher against lower ones (missing for the lowest category).
#' * `probability_tests`: Gives per outcome a Wald chi-square test
#'   (`statistic`, `df`, `p_value`, `boundary`) that classes share one
#'   distribution.
#'
#' A class with an empty category is a boundary estimate (`boundary` is
#' `TRUE`). Its probabilities have no standard error, its odds ratios are
#' missing, and the test is not formed. A category counts as empty when the
#' log-likelihood with its probability at zero is within `0.01` of the maximum,
#' whatever logit the search stopped at.
#'
#' ## A class variable per outcome
#'
#' With two formulas and two numbers in `n_classes`, for example
#' `n_classes = c(3, 2)`, each outcome has its own latent classes and the
#' second outcome's classes are regressed on the first's. This links two
#' developmental periods, or two processes, by their classes.
#'
#' It implements the sequential-process growth mixture of Mplus User's Guide
#' example 8.7 (`CLASSES = c1 (3) c2 (2); c2 ON c1;`). The outcomes must be
#' Gaussian and belong to `id`, with `class_level = "group"`.
#'
#' Here `random`, `random_cross_covariance`, `variance`, and `common` follow
#' the rules above, and classes share the covariance matrix of the random
#' effects (`random_covariance = "equal"`). Class covariates and
#' `residual_covariance` are not allowed. The outcomes need not be measured on
#' the same rows: `missing = "omit"` leaves a row out of the outcome it lacks.
#'
#' The result has the tables `coefficients`, `transitions`, `classes`,
#' `residual`, `random`, `fit`, `assignments`, `trajectories`, and `starts`. A
#' class pair with no members has no standard error. Use [compare_models()] to
#' compare class counts.
#'
#' ## Starting values
#'
#' Each start partitions the units, either randomly or, under
#' `search = "informed"`, via k-means on outcome levels and slopes over the
#' first numeric predictor. EM runs under conditional independence using
#' single-outcome M-steps. With residual covariance or random effects,
#' continued starts finish on the full likelihood by quasi-Newton with analytic
#' gradients scaled to each outcome's units.
#'
#' Starts where a class empties, a variance collapses, or the residual
#' covariance becomes singular are set aside.
#'
#' Classes are ordered by decreasing size, then by coefficients on ties.
#' Setting `seed` restores the caller's `.Random.seed` except for any reserve
#' Box-Muller normal draw, which base R does not expose.
#'
#' ## Convergence
#'
#' Newton steps take the reported start to a stationary point and inspect
#' curvature. From a saddle, search restarts along an ascent direction. An
#' inescapable saddle is reported as not converged.
#'
#' ## Standard errors
#'
#' Standard errors come from the observed information (Jacobian of the analytic
#' score), its sandwich over independent units, or the outer product of scores.
#' The last two are chosen with `"robust"` and `"opg"`.
#'
#' ## Identification and boundary estimates
#'
#' Covariance structures that the design cannot identify are rejected before
#' fitting:
#'
#' * residual covariance between outcomes never observed on the same row;
#' * random effects with too few observations per person to separate from
#'   residuals;
#' * random-effect covariances across outcomes observed on different persons;
#' * unpredicted categorical models with more parameters than free joint-table
#'   cells.
#'
#' Single-outcome parameter-count checks do not apply inside multi-outcome
#' fits.
#'
#' At the estimate, the information matrix can be singular, with no unit's
#' likelihood changing along a parameter direction. This brings a warning,
#' marks `identified` as `FALSE` in `fit`, and omits standard errors.
#'
#' Boundary estimates set `boundary` to `TRUE` and omit their standard errors
#' and Wald tests, with other estimates conditional on them. They are a
#' random-effect variance on its floor or singular `G_k`, a dispersion or
#' zero-inflation on a bound, and separation. Separation means that a category
#' of a discrete outcome is empty in a class or its counts there are all zero.
#'
#' @return
#' [mixture_regression()] returns the fitted model. Besides the tables above,
#' [get_results()] provides `inflation`, `membership`, `fit`, and `starts`.
#'
#' Trajectories report each class's `linear_predictor` (with offset and
#' interval) and `response` along the time variable, holding other numeric
#' predictors at their means and factors at their first level. `response` gives
#' the mean of the outcome:
#'
#' * for censored outcomes, the mean of the observed, censored values;
#' * for zero-inflated counts, the mean with its zero inflation and inflation
#'   covariates, and the count part's mean in `count_mean`;
#' * for ordinal outcomes, expected category `1` to `C`;
#' * for nominal outcomes, one row per `category` with its probability.
#'
#' Methods `print()`, `summary()`, `plot()`, [plot_trajectories()] (one panel
#' per outcome), [plot_coefficients()], `coef()`, `vcov()`, `confint()`,
#' `logLik()`, `nobs()`, and `predict()` work on the fit.
#' `predict(fit, newdata, type)` returns a data frame:
#'
#' * `"response"` gives the mean of every outcome on every row over the
#'   classes' prior probabilities (`outcome`, `row`, `fitted`).
#' * `"class_response"` gives class-specific means with `prior`.
#' * `"posterior"` gives each unit's class, probability, and class posteriors.
#' * `"class"` gives each unit's most likely class.
#'
#' For `"posterior"` and `"class"`, absent or missing outcomes in `newdata` are
#' omitted as in fitting.
#' @references
#' Gruen, B., & Leisch, F. (2008). FlexMix version 2: finite mixtures with
#' concomitant variables and varying and constant parameters. Journal of
#' Statistical Software, 28(4), 1-35.
#'
#' Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture
#' outcomes using the EM algorithm. Biometrics, 55(2), 463-469.
#'
#' Nagin, D. S., Jones, B. L., Passos, V. L., & Tremblay, R. E. (2018).
#' Group-based multi-trajectory modeling. Statistical Methods in Medical
#' Research, 27(7), 2015-2023.
#'
#' Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended
#' mixed models using latent classes and latent processes: the R package lcmm.
#' Journal of Statistical Software, 78(2), 1-56.
#'
#' Wedel, M., & DeSarbo, W. S. (1995). A mixture likelihood approach for
#' generalized linear models. Journal of Classification, 12(1), 21-55.
#' @seealso
#' [mixture_regression()]; growth-integration for random effects of a single
#' non-Gaussian outcome.
#' @examples
#' # Two classes of students, each with a score trajectory and a trajectory
#' # of the number of questions asked:
#' fit <- mixture_regression(list(score ~ week, questions ~ week),
#'                           data = study_hours, n_classes = 2,
#'                           family = c("gaussian", "poisson"), id = "student",
#'                           class_level = "group", n_starts = 2, seed = 1)
#' fit
#' as.data.frame(fit)
#' get_results(fit, "residual")
#'
#' \donttest{
#' # Two Gaussian outcomes whose residuals covary within classes:
#' joint <- mixture_regression(list(score ~ hours, sleep ~ hours),
#'                             data = study_hours, n_classes = 2,
#'                             id = "student", class_level = "group",
#'                             residual_covariance = "equal",
#'                             n_starts = 2, seed = 1)
#' get_results(joint, "residual")
#' }
#' @name multivariate-outcomes
NULL
