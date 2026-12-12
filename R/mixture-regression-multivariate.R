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

#' One value per outcome of an argument that takes one or one per outcome
#' @param value The argument as given, or `NULL` for its default.
#' @param choices The accepted values; the first is the default.
#' @param argument The argument's name.
#' @param outcomes The outcomes' names.
#' @return A character vector named by outcome.
#' @noRd
.mvr_per_outcome <- function(value, choices, argument, outcomes) {
  n <- length(outcomes)
  if (is.null(value)) return(stats::setNames(rep(choices[[1L]], n), outcomes))
  if (!is.character(value) || !length(value) %in% c(1L, n)) {
    stop(errorCondition(sprintf(paste(
      "`%s` must be one value, for every outcome, or one per outcome (%d)."),
      argument, n), class = "latents_bad_argument", call = NULL))
  }
  named <- !is.null(names(value)) && length(value) == n
  if (named && !setequal(names(value), outcomes)) {
    stop(errorCondition(sprintf(
      "The names of `%s` must be the outcomes: %s.", argument,
      paste(outcomes, collapse = ", ")), class = "latents_bad_argument", call = NULL))
  }
  if (named) value <- value[outcomes]
  matched <- vapply(unname(value), function(one) .latents_match_arg(one, choices, argument),
                    character(1))
  stats::setNames(rep_len(matched, n), outcomes)
}

#' One formula per outcome of an argument that takes names, a formula or a
#' list of either
#' @param value `NULL`, names, a one-sided formula, or a list with one of
#'   those (or `NULL`) per outcome.
#' @param argument The argument's name.
#' @param outcomes The outcomes' names.
#' @return A list of `NULL` or one-sided formulas, named by outcome.
#' @noRd
.mvr_formula_per_outcome <- function(value, argument, outcomes) {
  n <- length(outcomes)
  if (!is.list(value) || inherits(value, "formula")) {
    return(stats::setNames(rep(list(.mixture_as_formula(value, argument)), n), outcomes))
  }
  named <- !is.null(names(value)) && all(nzchar(names(value)))
  if ((named && !all(names(value) %in% outcomes)) || (!named && length(value) != n)) {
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
  two_sided <- vapply(formulas, function(one) {
    inherits(one, "formula") && length(one) == 3L
  }, logical(1))
  .latents_require(
    "A list `formula` must hold two-sided formulas, one per outcome" =
      length(formulas) >= 1L && all(two_sided),
    "`data` must be a data frame" = is.data.frame(args$data),
    "`n_classes` must be a single positive integer" = .mixture_is_count(args$n_classes),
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
    if ("residual_correlation" %in% given &&
        !identical(args$residual_correlation, "none")) "`residual_correlation`",
    if (!is.null(args$residual_time)) "`residual_time`",
    if ("defaults" %in% given && !identical(args$defaults, "latents")) "`defaults`")
  if (length(unsupported) > 0L) {
    bad_argument(sprintf(paste(
      "A mixture regression with several outcomes does not take %s; fit the",
      "outcomes one at a time for those models."), paste(unsupported, collapse = ", ")))
  }
  if (!is.null(args$weights)) {
    .latents_refuse_weights("a mixture regression with several outcomes")
  }
  family_choices <- c("gaussian", "binomial", "poisson", "negative_binomial",
                      "zero_inflated_poisson", "zero_inflated_negative_binomial",
                      "ordinal", "censored_normal", "nominal")
  family <- .mvr_per_outcome(if_given("family"), family_choices, "family", outcomes)
  variance <- .mvr_per_outcome(if_given("variance"), c("varying", "equal"), "variance",
                               outcomes)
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
  for_family <- function(values, applies, default) {
    if (length(unique(values)) == 1L) values[!applies] <- default
    values
  }
  normal <- family %in% c("gaussian", "censored_normal")
  dispersed <- normal | family %in% c("negative_binomial",
                                      "zero_inflated_negative_binomial")
  zero_inflated <- family %in% c("zero_inflated_poisson",
                                 "zero_inflated_negative_binomial")
  variance <- for_family(variance, dispersed, "varying")
  thresholds <- for_family(thresholds, family == "ordinal", "varying")
  inflation <- for_family(inflation, zero_inflated, "varying")
  link <- for_family(link, family %in% c("binomial", "ordinal"), "logit")
  if (!is.list(args$inflation_covariates) || inherits(args$inflation_covariates, "formula")) {
    inflation_covariates[!zero_inflated] <- list(NULL)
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
  if (isTRUE(args$random_cross_covariance) && isTRUE(args$random_diagonal)) {
    bad_argument(paste("`random_diagonal = TRUE` sets every covariance of the random",
                       "effects to zero, so `random_cross_covariance` cannot be TRUE."))
  }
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
  options <- list(family = family, variance = variance, thresholds = thresholds,
                  inflation = inflation, censoring = censoring, link = link,
                  common = common, random = random,
                  inflation_covariates = inflation_covariates)
  spec <- .mvr_spec(formulas, args$data, as.integer(args$n_classes), options, args$id,
                    class_level, membership, args$min_variance, missing,
                    residual_covariance, random_covariance, isTRUE(args$random_diagonal),
                    isTRUE(args$random_cross_covariance))
  n_starts <- as.integer(args$n_starts)
  max_iter <- as.integer(args$max_iter)
  fit <- .mixture_with_seed(args$seed, .mvr_fit(spec, n_starts, max_iter, args$tol,
                                                select_start, search))
  fit$call <- call
  fit$settings <- list(n_starts = n_starts, max_iter = max_iter, tol = args$tol,
                       min_variance = args$min_variance, seed = args$seed,
                       select_start = select_start, search = search)
  if (!identical(vcov_type, "none")) fit$inference <- .mvr_inference(fit, vcov_type)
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
             all.vars(options$inflation_covariates[[outcome]] %||% ~1)))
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
  incomplete <- !Reduce(`&`, has)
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
    spec <- .mixture_spec(
      formulas[[outcome]], data[rows, , drop = FALSE], 1L, family, NULL, "observation",
      1L, options$common[[outcome]], no_formula, no_formula,
      options$variance[[outcome]], min_variance, "error",
      random = options$random[[outcome]],
      thresholds = options$thresholds[[outcome]], inflation = options$inflation[[outcome]],
      inflation_covariates = options$inflation_covariates[[outcome]],
      censoring = if (identical(family, "censored_normal")) options$censoring[[outcome]],
      link = options$link[[outcome]])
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
  list(outcomes = specs, outcome_names = outcomes, n_outcomes = length(outcomes),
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
    if (isTRUE(outcome$in_block)) return(NULL)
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

#' Whether a class emptied or a residual variance reached its floor
#' @noRd
.mvr_degenerate <- function(spec, params, expectation) {
  sizes <- colSums(expectation$tau)
  collapsed <- vapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    .mixture_normal(outcome$family) && !isTRUE(outcome$in_block) &&
      any(params$outcomes[[name]]$sigma2 <= outcome$min_variance * (1 + 1e-8))
  }, logical(1))
  floored <- !is.null(spec$block) && !is.null(params$block) &&
    any(vapply(params$block$sigma, function(sigma) {
      any(diag(sigma) <= exp(2 * spec$block$sigma_floor) * (1 + 1e-6))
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
#' @return A data frame with one row per packed coordinate: `name`, `part`
#'   (an outcome's name, `"block"` or `"membership"`) and `local` (the name
#'   within the part).
#' @noRd
.mvr_layout <- function(spec, params) {
  parts <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    local <- names(.mixture_pack(outcome, params$outcomes[[name]]))
    local <- local[.mvr_own(outcome, local)]
    data.frame(part = rep(name, length(local)), local = local)
  })
  block <- if (!is.null(spec$block)) {
    data.frame(part = "block", local = names(.mtraj_pack(spec$block, params$block)))
  }
  mixing <- names(.mixture_structure_pack(spec$structure, params))
  layout <- rbind(do.call(rbind, parts), block,
                  data.frame(part = rep("membership", length(mixing)), local = mixing))
  layout$name <- ifelse(layout$part %in% spec$outcome_names,
                        paste(layout$part, layout$local, sep = "."), layout$local)
  layout[c("name", "part", "local")]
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
    .mtraj_unpack(spec$block, unname(theta[layout$part == "block"]))
  }
  params$outcomes <- stats::setNames(lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    current <- template$outcomes[[name]]
    full <- .mixture_pack(outcome, current)
    full[.mvr_own(outcome, names(full))] <- theta[layout$part == name]
    unpacked <- .mixture_unpack(outcome, full, current)
    if (isTRUE(outcome$in_block)) {
      b <- match(name, spec$block$members)
      unpacked$sigma2 <- vapply(block_values$sigma, function(matrix) matrix[b, b],
                                numeric(1))
    }
    unpacked
  }), spec$outcome_names)
  if (!is.null(spec$block)) params$block <- block_values
  .mixture_structure_unpack(spec$structure, unname(theta[layout$part == "membership"]),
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

#' Lower bounds of the packed vector
#' @noRd
.mvr_lower <- function(spec, params) {
  layout <- .mvr_layout(spec, params)
  lower <- rep(-Inf, nrow(layout))
  if (!is.null(spec$block)) lower[layout$part == "block"] <- .mtraj_lower(spec$block)
  outcome_floor <- vapply(seq_len(nrow(layout)), function(index) {
    if (!layout$part[[index]] %in% spec$outcome_names) return(-Inf)
    outcome <- spec$outcomes[[layout$part[[index]]]]
    if (startsWith(layout$local[[index]], "log_sigma.")) 0.5 * log(outcome$min_variance) else
      if (startsWith(layout$local[[index]], "log_dispersion.")) log(.latents_min_dispersion) else
        -Inf
  }, numeric(1))
  pmax(lower, outcome_floor)
}

#' Finish a start on the full likelihood by quasi-Newton
#'
#' The block's covariance parameters start from the fit without them
#' (`.mtraj_start()`); L-BFGS-B with the analytic gradient then maximizes the
#' likelihood of the whole model, the factors' diagonals bounded by their
#' floors.
#' @param spec The specification, with its block.
#' @param params The parameters of the fit under conditional independence.
#' @param max_iter Iteration limit.
#' @param tol Convergence tolerance, per observed value.
#' @return A list with `params`, `expectation`, `converged` and `iterations`.
#' @noRd
.mvr_finish <- function(spec, params, max_iter, tol) {
  block <- spec$block
  if (!is.null(block)) {
    variances <- vapply(block$members, function(name) params$outcomes[[name]]$sigma2,
                        numeric(spec$n_classes))
    start <- .mtraj_start(block, t(matrix(variances, spec$n_classes, block$n_members)))
    params$block <- .mtraj_unpack(block, .mtraj_pack(block, start))
  }
  theta <- .mvr_pack(spec, params)
  lower <- .mvr_lower(spec, params)
  upper <- rep(Inf, length(theta))
  # A zero-inflation logit keeps the bounds EM gives it.
  inflation <- grepl("\\.logit_inflation\\.(class_[0-9]+|all)$", names(theta))
  lower[inflation] <- .latents_min_inflation_logit
  upper[inflation] <- -.latents_min_inflation_logit
  value <- function(v) {
    current <- .mvr_expectation(spec, .mvr_unpack(spec, v, params))$log_likelihood
    if (is.finite(current)) -current else .Machine$double.xmax / 1e10
  }
  gradient <- function(v) {
    current <- .mvr_unpack(spec, v, params)
    -colSums(.mvr_unit_scores(spec, current, .mvr_expectation(spec, current, TRUE)))
  }
  # L-BFGS-B stops when a step changes the likelihood by a thousandth of what
  # stops EM (`tol` per observed value): a quasi-Newton step is far longer
  # than an EM step, and an estimate on a bound would otherwise creep.
  finish <- .latents_quasi_newton(
    theta, lower, value, gradient, tol,
    list(maxit = max(max_iter, 1L), pgtol = 0,
         factr = max(10, 1e-3 * tol / .Machine$double.eps)),
    scale = spec$n_observations, upper = upper)
  if (finish$improved) params <- .mvr_unpack(spec, finish$par, params)
  list(params = params, expectation = .mvr_expectation(spec, params),
       converged = finish$improved && finish$converged, iterations = NA_integer_)
}

#' Newton steps on the full likelihood from a converged start
#'
#' EM and L-BFGS-B stop on the change of the likelihood, which leaves the
#' scores small but not zero. Newton's method with the observed information
#' (the Jacobian of the analytic score) takes the reported start to the
#' maximum itself. A step is halved until the likelihood does not fall;
#' coordinates on a bound are held; where the information is not positive
#' definite the start is returned as it is.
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
  lower <- .mvr_lower(spec, params)
  theta <- .mvr_pack(spec, params)
  value <- value_at(theta)
  # A genuine loop: each step starts from the point the last one reached.
  for (step in seq_len(max_steps)) {
    scores <- score_at(theta)
    free <- !.mvr_boundary(spec, .mvr_unpack(spec, theta, params), theta)
    total <- colSums(scores)
    if (!any(free) || max(abs(total[free])) <= score_tolerance) break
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
      pmax(theta + direction / 2^halving, lower)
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
  launches <- c(list(first), if (k > 1L) c(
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
  finalists <- utils::head(order(-screened_value),
                           max(2L, ceiling(length(screened) / 2)))
  results <- lapply(seq_along(screened), function(start) {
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
      "Every one of the %d starts degenerated: a class emptied or a residual",
      "variance collapsed. Fewer classes, more starts, or a larger `min_variance`",
      "may help."), length(results)), class = "latents_no_valid_start", call = NULL))
  }
  if (any(degenerate)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d starts degenerated (an emptied class or a collapsed variance)",
      "and were set aside."), sum(degenerate), length(results)),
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
  if (chosen$converged) {
    newton <- .mvr_newton(spec, chosen$params)
    chosen[c("params", "expectation")] <- newton[c("params", "expectation")]
    log_likelihood[best] <- newton$expectation$log_likelihood
  }
  tolerance <- .latents_replication_tolerance(spec$n_observations)
  # Deterministic labels: classes by decreasing size.
  class_order <- order(-round(colSums(chosen$expectation$tau), 8), seq_len(k))
  params <- .mvr_permute(spec, chosen$params, class_order)
  expectation <- .mvr_expectation(spec, params)
  theta <- .mvr_pack(spec, params)
  boundary <- .mvr_boundary(spec, params, theta)
  if (any(boundary & startsWith(names(theta), "random_cholesky."))) {
    warning(warningCondition(paste(
      "A random effect's variance is at its floor, or the random effects'",
      "covariance matrix is singular: a boundary estimate. Its standard errors",
      "are not available; a simpler `random` may describe the data."),
      class = "latents_random_boundary", call = NULL))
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
    converged = chosen$converged, iterations = as.integer(chosen$iterations),
    starts = starts,
    n_best_replicated = sum(usable & abs(log_likelihood - log_likelihood[best]) <=
                              tolerance),
    replication_tolerance = tolerance, boundary = any(boundary)),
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
#' ordinal threshold gap at zero), and the block's factor diagonals and
#' residual standard deviations on their floors.
#' @param spec The specification.
#' @param params The parameter list.
#' @param theta The packed vector.
#' @return A logical vector over `theta`.
#' @noRd
.mvr_boundary <- function(spec, params, theta) {
  layout <- .mvr_layout(spec, params)
  held <- rep(FALSE, length(theta))
  per_outcome <- lapply(spec$outcome_names, function(name) {
    at <- which(layout$part == name)
    local <- stats::setNames(theta[at], layout$local[at])
    list(at = at, held = .mixture_boundary_coordinates(spec$outcomes[[name]], local,
                                                       params$outcomes[[name]]))
  })
  held <- Reduce(function(flags, piece) {
    flags[piece$at] <- piece$held
    flags
  }, per_outcome, held)
  if (!is.null(spec$block)) {
    at <- which(layout$part == "block")
    held[at] <- theta[at] <= .mtraj_lower(spec$block) + 1e-6
  }
  held
}

#' Covariance of the packed estimates
#'
#' The observed information is the numerical Jacobian of the total analytic
#' score, each coordinate stepped by a thousandth of its standard-error
#' scale; `"robust"` is the sandwich over the units, `"opg"` the outer
#' product of the unit scores. A coordinate on a bound is held: it has no
#' standard error and the others are conditional on it.
#'
#' @param fit A `latents_multivariate_regression` fit.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list with `theta`, `vcov`, `vcov_type`, `information`,
#'   `score_norm` and `held`.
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
  held <- .mvr_boundary(spec, params, theta)
  free <- !held
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    .inference_score_information(function(point) colSums(score_at(point)), theta, 1e-3,
                                 scheme = "central", h_rule = "scaled",
                                 scale = 1 / sqrt(colSums(scores^2)))
  dimnames(information) <- list(names(theta), names(theta))
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(spec$n_units, sum(free), "A robust regression covariance",
                               unit = "independent units")
    .inference_require_rank(scores[, free, drop = FALSE], paste(
      "The unit scores are rank deficient; robust inference is unavailable."))
  }
  inverse <- .mixture_invert(information[free, free, drop = FALSE])
  vcov <- matrix(NA_real_, length(theta), length(theta),
                 dimnames = list(names(theta), names(theta)))
  vcov[free, free] <- if (identical(vcov_type, "robust")) {
    .inference_sandwich(inverse, crossprod(scores[, free, drop = FALSE]), spec$n_units)
  } else inverse
  vcov[free, free] <- (vcov[free, free] + t(vcov[free, free])) / 2
  list(theta = theta, vcov = vcov, vcov_type = vcov_type, information = information,
       score_norm = max(abs(colSums(scores[, free, drop = FALSE]))), held = held)
}

#' Mixture regression with several outcomes: multivariate outcomes and
#' parallel-process (multi-trajectory) mixtures
#'
#' @description
#' `mixture_regression()` with a list of formulas, one per outcome, fits one
#' set of latent classes to several dependent variables at once. Each
#' outcome has its own formula, its own family and its own class-specific
#' or class-invariant coefficients. With repeated measures (`id`,
#' `class_level = "group"`) and time in the formulas, the classes are sets of
#' trajectories, one per outcome: the group-based multi-trajectory model of
#' Nagin, Jones, Passos and Tremblay (2018) and, with `random`, the
#' parallel-process growth mixture model.
#'
#' @details
#' Given the class, the outcomes are independent:
#' \deqn{L = \prod_u \sum_k \pi_{uk} \prod_j \prod_{i \in u} f_{jk}(y_{ij}),}{
#'   L = prod_u sum_k pi_uk prod_j prod_(i in u) f_jk(y_ij),}
#' with \eqn{u} a unit (a row, or the rows of one `id` under
#' `class_level = "group"`), \eqn{\pi_{uk}}{pi_uk} the multinomial logit of
#' `membership`, and \eqn{f_{jk}}{f_jk} the density of outcome \eqn{j} under
#' the regression of class \eqn{k}, of any family of [mixture_regression()].
#' A row that lacks an outcome (or one of its predictors) is left out of
#' that outcome only (`missing = "omit"`), so outcomes may be measured on
#' different occasions, and an outcome measured once per person (a distal
#' outcome) is given on one of the person's rows.
#'
#' The Gaussian outcomes can be related beyond that:
#' \describe{
#'   \item{`residual_covariance`}{`"none"` (default) keeps their residuals
#'     independent. `"equal"` estimates the covariance matrix of the
#'     residuals of the Gaussian outcomes of one row, shared by the classes
#'     (Mplus's default for `y1 WITH y2`); `"varying"` one matrix per class.
#'     The residual variances are then part of that matrix, so `variance`
#'     follows it.}
#'   \item{`random`}{Random effects of a Gaussian outcome, as names or a
#'     one-sided formula applied to every Gaussian outcome, or a list with
#'     one entry per outcome (`NULL` for none). Each outcome has its own
#'     random effects; `random_covariance` (`"varying"` or `"equal"`) and
#'     `random_diagonal` are as for one outcome.}
#'   \item{`random_cross_covariance`}{`FALSE` (default): the random effects
#'     of different outcomes are uncorrelated, as in `lcmm::mpjlcmm()`.
#'     `TRUE`: they covary freely, as the growth factors of Mplus's
#'     parallel-process model do by default.}
#' }
#' For person \eqn{i} in class \eqn{k} the stacked Gaussian outcomes are
#' then normal with mean \eqn{X_i \beta_k} and covariance
#' \eqn{Z_i G_k Z_i' + R_{ik}}{Z_i G_k Z_i' + R_ik}, with \eqn{Z_i} the
#' outcomes' random-effect designs side by side, \eqn{G_k} the covariance
#' matrix of all random effects and \eqn{R_{ik}}{R_ik} the residual
#' covariance. Random effects of a non-Gaussian outcome are not available
#' with several outcomes.
#'
#' @section Arguments per outcome:
#' `formula` is a list of two-sided formulas; its names (by default the
#' response variables) name the outcomes in every table. `family`,
#' `variance`, `thresholds`, `inflation`, `censoring` and `link` take one
#' value, for every outcome they apply to, or one per outcome (in order, or
#' named). `common`, `random` and `inflation_covariates` take names or a
#' formula, applied to every outcome, or a list named by outcome, as in
#' `common = list(maths = ~ age)`. `membership`, `id`, `class_level`,
#' `n_starts`, `seed`, `missing`, `select_start` and `vcov_type` are as for
#' one outcome. Sampling weights, group classes, known classes, coefficient
#' constraints, correlated residuals over time and occasion-specific
#' variances are not available with several outcomes
#' (`latents_bad_argument`, `latents_unsupported_weights`).
#'
#' @section Estimation:
#' Every start is a partition of the units: random ones and, under
#' `search = "informed"`, k-means partitions of each unit's outcome levels
#' (and slopes over the first numeric predictor). EM is run under
#' conditional independence with the M-steps of the single-outcome models;
#' with a residual covariance or random effects, each continued start is
#' then finished on the full likelihood by quasi-Newton with analytic
#' gradients. Standard errors come from the observed information (the
#' Jacobian of the analytic score), its sandwich over the units
#' (`"robust"`) or the outer product of the scores (`"opg"`). A random
#' effect's variance on its floor, or a singular random-effects covariance
#' matrix, is a boundary estimate: it is warned about
#' (`latents_random_boundary`) and has no standard error. The
#' single-outcome identification checks do not apply to an outcome that is
#' one of several; a model the data do not identify shows as a singular
#' information matrix (`latents_singular_information`).
#'
#' @return `mixture_regression()` then returns a
#'   `latents_multivariate_regression` fit. [get_results()] returns its
#'   tables: `"coefficients"` (also `as.data.frame(fit)`), one row per
#'   outcome, class and term with the estimate, standard error, confidence
#'   limits and p-value; `"classes"`; `"residual"` (residual standard
#'   deviations, dispersions, and residual covariances and correlations);
#'   `"random"` (variances, covariances and correlations of the random
#'   effects, by outcome and term); `"inflation"`; `"membership"`; `"fit"`;
#'   `"assignments"` (one row per unit); `"trajectories"` (each class's mean
#'   of every outcome along the time variable, other numeric predictors at
#'   their means and factors at their first level); and `"starts"`.
#'   `print()`, `summary()`, `plot()`, [plot_trajectories()] (one panel per
#'   outcome), [plot_coefficients()], `coef()`, `vcov()`, `confint()`,
#'   `logLik()` and `nobs()` apply.
#'
#' @references
#' Gruen, B., & Leisch, F. (2008). FlexMix version 2: finite mixtures with concomitant variables and varying and constant parameters. Journal of Statistical Software, 28(4), 1-35.
#'
#' Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture outcomes using the EM algorithm. Biometrics, 55(2), 463-469.
#'
#' Nagin, D. S., Jones, B. L., Passos, V. L., & Tremblay, R. E. (2018). Group-based multi-trajectory modeling. Statistical Methods in Medical Research, 27(7), 2015-2023.
#'
#' Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended mixed models using latent classes and latent processes: the R package lcmm. Journal of Statistical Software, 78(2), 1-56.
#'
#' Wedel, M., & DeSarbo, W. S. (1995). A mixture likelihood approach for generalized linear models. Journal of Classification, 12(1), 21-55.
#'
#' @seealso [mixture_regression()]; [growth-integration] for random effects
#'   of a single non-Gaussian outcome.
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
