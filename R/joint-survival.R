# Joint latent class model of a repeated Gaussian outcome and a time to an
# event: a growth mixture and a survival mixture with one class variable.
#
# Person i has repeated measures y_i and a possibly right-censored time
# (t_i, d_i). Given the class k the two parts are independent:
#
#   L = prod_i sum_k pi_ik N(y_i; X_i beta_k + C_i c, Z_i G_k Z_i' + s2_k I)
#                         h_k(t_i | x_i)^d_i S_k(t_i | x_i),
#
# with pi_ik a multinomial logit of the membership covariates, the first
# factor the marginal density of the linear mixed model of class k (random
# effects integrated in closed form: the Gaussian block of
# R/growth-multitrajectory.R with one outcome) and the second the density of
# the survival regression of class k, exactly that of the survival mixtures
# (R/survival-mixture.R): an accelerated failure time model (exponential,
# Weibull, log-normal, log-logistic) or the Cox model with a Breslow baseline
# shared by the classes and a class intercept.
#
# Estimation. A generalized EM over the classes only: the E-step gives the
# class posteriors, the M-step moves the survival part by the M-step of the
# survival mixtures (the Cox baseline profiled out) and the growth part by a
# bounded quasi-Newton search on its weighted log density. The best starts
# are then finished by quasi-Newton (L-BFGS-B, the floors of the variances as
# bounds) on the log likelihood itself with its analytic gradient. The
# observed information is the numerical Jacobian of that gradient.
#
# References: Lin, H., Turnbull, B. W., McCulloch, C. E., & Slate, E. H.
# (2002). Latent class models for joint analysis of longitudinal biomarker
# and event process data. Journal of the American Statistical Association,
# 97, 53-65. Proust-Lima, C., Sene, M., Taylor, J. M. G., & Jacqmin-Gadda, H.
# (2014). Joint latent class models for longitudinal and time-to-event data:
# a review. Statistical Methods in Medical Research, 23, 74-90. Proust-Lima,
# C., Philipps, V., & Liquet, B. (2017). Estimation of extended mixed models
# using latent classes and latent processes: the R package lcmm. Journal of
# Statistical Software, 78(2), 1-56.

#' The survival families of a joint model
#' @noRd
.jsurv_families <- c("weibull", "exponential", "lognormal", "loglogistic", "cox",
                     "discrete_survival")

#' Is the outcome of a formula written `Surv(time, event)`?
#' @param one A formula.
#' @return `TRUE` or `FALSE`.
#' @noRd
.jsurv_is_surv <- function(one) {
  if (!inherits(one, "formula") || length(one) != 3L) return(FALSE)
  outcome <- one[[2L]]
  is.call(outcome) && (identical(outcome[[1L]], quote(Surv)) ||
                         identical(outcome[[1L]], quote(survival::Surv)))
}

#' Does a list of formulas hold a time-to-event outcome?
#' @param formulas The list `formula` of `mixture_regression()`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.jsurv_is_joint <- function(formulas) {
  any(vapply(formulas, .jsurv_is_surv, logical(1)))
}

#' Fit a joint latent class model of a trajectory and a time to an event
#'
#' The branch of `mixture_regression()` for a list of two formulas, one of
#' them with a `Surv()` outcome.
#' @param args The evaluated arguments of `mixture_regression()`.
#' @param given The names of the arguments the caller gave.
#' @param call The call, stored with the fit.
#' @return A `latents_joint_survival` fit.
#' @noRd
.jsurv_mixture_regression <- function(args, given, call) {
  bad_argument <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if_given <- function(name) if (name %in% given) args[[name]]
  formulas <- args$formula
  two_sided <- vapply(formulas, function(one) {
    inherits(one, "formula") && length(one) == 3L
  }, logical(1))
  is_surv <- vapply(formulas, .jsurv_is_surv, logical(1))
  if (length(formulas) != 2L || !all(two_sided) || sum(is_surv) != 1L) {
    bad_argument(paste(
      "A joint model with a time to an event takes two formulas: one repeated",
      "Gaussian outcome and one `Surv(time, event)` outcome, as in",
      "`list(score = y ~ time, event = Surv(years, died) ~ age)`."))
  }
  allowed <- c("formula", "data", "n_classes", "family", "id", "class_level", "common",
               "membership", "variance", "n_starts", "max_iter", "tol", "min_variance",
               "seed", "missing", "select_start", "vcov_type", "random",
               "random_covariance", "random_diagonal", "search", "residual_time")
  # One class variable, of persons: `n_group_classes = 1`, its default, says
  # nothing more; any other value asks for group classes the model has not.
  if ("n_group_classes" %in% given) {
    if (!isTRUE(.mixture_is_count(args$n_group_classes)) || args$n_group_classes != 1L) {
      bad_argument(paste(
        "A joint model with a time to an event has one class variable, that of the",
        "persons: `n_group_classes` must be 1."))
    }
    given <- setdiff(given, "n_group_classes")
  }
  refused <- setdiff(given, allowed)
  if (length(refused) > 0L) {
    bad_argument(sprintf(paste(
      "%s not available for a joint model with a time to an event, which takes %s."),
      paste(paste(sprintf("`%s`", refused), collapse = ", "),
            if (length(refused) > 1L) "are" else "is"),
      paste(sprintf("`%s`", allowed[-(1:3)]), collapse = ", ")))
  }
  .survmix_check_controls(args$n_classes, args$n_starts, args$max_iter, args$tol,
                          args$seed, args$min_variance)
  .latents_require(
    "`id` must be a single column name" =
      is.character(args$id) && length(args$id) == 1L && !is.na(args$id),
    "`random_diagonal` must be TRUE or FALSE" =
      isTRUE(args$random_diagonal) || isFALSE(args$random_diagonal))
  outcomes <- names(formulas) %||% rep("", 2L)
  responses <- ifelse(is_surv, "event",
                      vapply(formulas, function(one) deparse1(one[[2L]]), character(1)))
  outcomes[!nzchar(outcomes)] <- responses[!nzchar(outcomes)]
  if (anyDuplicated(outcomes) > 0L || any(grepl("[.:~]", outcomes))) {
    bad_argument(paste(
      "The outcomes need distinct names without `.`, `:` or `~`: name the",
      "formulas of the list, as in `list(score = y ~ time, event = Surv(t, d) ~ 1)`."))
  }
  names(formulas) <- outcomes
  class_level <- .latents_match_arg(args$class_level, c("observation", "group"),
                                    "class_level")
  if (!identical(class_level, "group")) {
    bad_argument(paste(
      "A joint model classifies persons, each with repeated measures and one",
      "time to the event: give `id` and `class_level = \"group\"`."))
  }
  # One family: that of the time to the event. Two: one per outcome.
  family <- if_given("family") %||% "weibull"
  if (!is.character(family) || !length(family) %in% c(1L, 2L)) {
    bad_argument("`family` must be the survival family, or one family per outcome.")
  }
  if (length(family) == 2L) {
    named <- .mvr_named(family, "family", outcomes)
    if (!named) names(family) <- outcomes
    if (!identical(unname(family[[outcomes[!is_surv]]]), "gaussian")) {
      bad_argument(sprintf(paste(
        "The repeated outcome of a joint model with a time to an event is",
        "Gaussian: `family` is \"%s\" for %s."), family[[outcomes[!is_surv]]],
        outcomes[!is_surv]))
    }
    family <- unname(family[[outcomes[is_surv]]])
  }
  family <- .latents_match_arg(family, .jsurv_families, "family")
  variance <- .mvr_per_outcome(if_given("variance"),
                               c("varying", "equal", "occasion", "occasion_by_class"),
                               "variance", outcomes)
  by_occasion <- variance %in% c("occasion", "occasion_by_class")
  # One value for both outcomes: the occasions are the repeated outcome's.
  if (by_occasion[is_surv] && isTRUE(attr(variance, "broadcast"))) {
    variance[is_surv] <- "varying"
    by_occasion[is_surv] <- FALSE
  }
  if (by_occasion[is_surv]) {
    bad_argument(sprintf(paste(
      "`variance = \"%s\"` gives each occasion of the repeated outcome its own",
      "residual variance; name the outcome, as in `variance = c(%s = \"%s\")`."),
      variance[[outcomes[is_surv]]], outcomes[!is_surv], variance[[outcomes[is_surv]]]))
  }
  shaped <- !family %in% c("exponential", "cox", "discrete_survival")
  if (!shaped && !isTRUE(attr(variance, "broadcast")) &&
      identical(variance[[outcomes[is_surv]]], "equal")) {
    bad_argument(sprintf(paste(
      "`variance = \"equal\"` for %s shares the scale of log time between the",
      "classes, and the %s model has none."), outcomes[is_surv], family))
  }
  common <- .mvr_formula_per_outcome(args$common, "common", outcomes)
  random <- args$random
  if (is.list(random) && !inherits(random, "formula")) {
    random <- .mvr_formula_per_outcome(random, "random", outcomes)
    if (!is.null(random[[outcomes[is_surv]]])) {
      bad_argument(paste("Random effects (`random`) belong to the repeated outcome;",
                         "the time to the event has none."))
    }
    random <- random[[outcomes[!is_surv]]]
  } else random <- .mixture_as_formula(random, "random")
  missing <- .latents_match_arg(args$missing, c("error", "omit"), "missing")
  select_start <- .latents_match_arg(args$select_start, c("likelihood", "converged"),
                                     "select_start")
  vcov_type <- .latents_match_arg(args$vcov_type, c("observed", "robust", "opg", "none"),
                                  "vcov_type")
  search <- .latents_match_arg(args$search, c("informed", "random"), "search")
  random_covariance <- .latents_match_arg(
    args$random_covariance, c("varying", "equal", "proportional"), "random_covariance")
  if (identical(random_covariance, "proportional")) {
    bad_argument(paste("`random_covariance = \"proportional\"` is not available for a",
                       "joint model; use \"varying\" or \"equal\"."))
  }
  # Occasion-specific residual variances: the occasions are the values of a
  # time column, named as in a growth mixture (R/growth-mixture-occasion.R).
  occasion_time <- if (by_occasion[!is_surv]) {
    .growth_occasion_time(variance[[outcomes[!is_surv]]], "none", if_given("residual_time"),
                          random, formulas[[outcomes[!is_surv]]], args$data)
  } else if ("residual_time" %in% given) {
    bad_argument(paste(
      "`residual_time` names the occasions of occasion-specific residual",
      "variances: give `variance = \"occasion\"` for the repeated outcome as well."))
  }
  if (is.null(random) && (isTRUE(args$random_diagonal) || "random_covariance" %in% given)) {
    bad_argument(paste("`random_covariance` and `random_diagonal` describe the random",
                       "effects; give `random` as well."))
  }
  .survmix_refuse_opg(family, vcov_type)
  membership <- .mixture_as_formula(args$membership, "membership")
  spec <- .jsurv_spec(formulas, is_surv, args$data, as.integer(args$n_classes), family,
                      args$id, common, membership, random, variance, random_covariance,
                      isTRUE(args$random_diagonal), args$min_variance, missing,
                      occasion_time)
  n_starts <- as.integer(args$n_starts)
  max_iter <- as.integer(args$max_iter)
  fit <- .mixture_with_seed(args$seed, .jsurv_fit(spec, n_starts, max_iter, args$tol,
                                                  select_start, search))
  fit$call <- call
  fit$settings <- list(n_starts = n_starts, max_iter = max_iter, tol = args$tol,
                       min_variance = args$min_variance, seed = args$seed,
                       select_start = select_start, search = search)
  class(fit) <- "latents_joint_survival"
  if (!identical(vcov_type, "none")) fit$inference <- .jsurv_inference(fit, vcov_type)
  fit
}

#' Build the specification of a joint model
#'
#' The repeated outcome gets the specification of the single-outcome engine
#' on its complete rows and the Gaussian block of
#' R/growth-multitrajectory.R; the time to the event the specification of the
#' survival mixtures on one row per person, with the membership model. The
#' time, the event indicator, the survival predictors and the membership
#' covariates must be constant within a person.
#'
#' @param formulas The two formulas, named by outcome.
#' @param is_surv Which of them has the `Surv()` outcome.
#' @param data,n_classes,family,id,membership,random,min_variance,missing As
#'   in `mixture_regression()`; `family` is the survival family.
#' @param common One-sided formulas (or `NULL`), named by outcome.
#' @param variance `"varying"` or `"equal"`, named by outcome.
#' @param random_covariance,random_diagonal The random effects' covariance.
#' @return A list: `growth` (the outcome's specification, with its `stacked`
#'   designs in the block's order), `block`, `survival` (the survival
#'   specification, in the caller's coordinates), the persons (`unit_levels`,
#'   `n_units`) and what the methods read.
#' @noRd
.jsurv_spec <- function(formulas, is_surv, data, n_classes, family, id, common, membership,
                        random, variance, random_covariance, random_diagonal, min_variance,
                        missing, occasion_time = NULL) {
  refuse <- function(message, class = "latents_bad_data") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  outcomes <- names(formulas)
  growth_name <- outcomes[!is_surv]
  survival_name <- outcomes[is_surv]
  growth_formula <- formulas[[growth_name]]
  survival_formula <- formulas[[survival_name]]
  if ("." %in% all.vars(survival_formula[[3L]])) {
    refuse(paste("Name the predictors of the time to the event: `.` would take the",
                 "repeated outcome and its time variable too."), "latents_bad_argument")
  }
  if (!isTRUE(attr(stats::terms(membership), "intercept") == 1L)) {
    refuse("`membership` must keep its intercept.", "latents_bad_argument")
  }
  growth_variables <- unique(c(all.vars(growth_formula),
                               all.vars(common[[growth_name]] %||% ~1),
                               all.vars(random %||% ~1), occasion_time))
  person_variables <- unique(c(all.vars(survival_formula),
                               all.vars(common[[survival_name]] %||% ~1),
                               all.vars(membership)))
  absent <- setdiff(c(id, growth_variables, person_variables), names(data))
  if (length(absent) > 0L) {
    refuse(sprintf("`data` has no column%s %s.", if (length(absent) > 1L) "s" else "",
                   paste(sprintf("`%s`", absent), collapse = ", ")))
  }
  has_id <- !is.na(data[[id]])
  has_person <- stats::complete.cases(data[person_variables]) & has_id
  has_growth <- stats::complete.cases(data[growth_variables]) & has_person
  if (!all(has_growth)) {
    if (identical(missing, "error")) {
      refuse(sprintf(paste(
        "%d of %d rows have a missing value in a variable the model uses.",
        "Describe the missingness first; pass `missing = \"omit\"` to leave out",
        "the rows without the repeated outcome and the persons without a time,",
        "an event indicator, a survival predictor or a membership covariate."),
        sum(!has_growth), nrow(data)), "latents_missing_data")
    }
    .multilpa_notice(sprintf(
      "%d incomplete rows were left out; %d rows are fitted.", sum(!has_growth),
      sum(has_growth)), "latents_rows_dropped")
  }
  kept_rows <- which(has_growth)
  if (length(kept_rows) == 0L) refuse("No row has the repeated outcome with its predictors.")
  unit_values <- data[[id]][kept_rows]
  .jsurv_warn_persons_dropped(data[[id]], has_id, has_person, has_growth, growth_name,
                              survival_name)
  unit_levels <- sort(unique(unit_values))
  unit_of_row <- match(unit_values, unit_levels)
  n_units <- length(unit_levels)
  if (n_units <= n_classes) {
    refuse(sprintf("%d persons cannot support %d classes.", n_units, n_classes))
  }
  first <- match(seq_len(n_units), unit_of_row)
  kept <- data[kept_rows, , drop = FALSE]
  varying <- person_variables[vapply(person_variables, function(variable) {
    values <- kept[[variable]]
    any(values != values[first][unit_of_row])
  }, logical(1))]
  if (length(varying) > 0L) {
    refuse(sprintf(paste(
      "%s %s within some persons (`%s`). The time to the event, its indicator, its",
      "predictors and the membership covariates describe a person: repeat one",
      "value on every row of the person."),
      paste(sprintf("`%s`", varying), collapse = ", "),
      if (length(varying) > 1L) "vary" else "varies", id))
  }
  no_formula <- stats::as.formula("~ 1", env = baseenv())
  growth <- .mixture_spec(
    growth_formula, kept, 1L, "gaussian", NULL, "observation", 1L, common[[growth_name]],
    no_formula, no_formula,
    # The outcome's own specification knows one residual variance; the
    # occasions' are the block's.
    switch(variance[[growth_name]], occasion = "equal", occasion_by_class = "varying",
           variance[[growth_name]]),
    min_variance, "error", random = random, joint = TRUE)
  if (!is.null(occasion_time)) {
    growth$occasion <- .mvr_occasions(
      kept[[occasion_time]][growth$kept_rows], occasion_time,
      unit_of_row[growth$kept_rows], n_units,
      identical(variance[[growth_name]], "occasion_by_class"), growth_name)
  }
  growth$n_classes <- n_classes
  growth$kept_rows <- kept_rows[growth$kept_rows]
  growth$unit_index <- unit_of_row
  growth$name <- growth_name
  block <- .mtraj_block(list(growth), n_units, n_classes, "none", random_covariance,
                        random_diagonal, FALSE)
  .mtraj_check_identified(block)
  position <- block$position[[1L]]
  growth$stacked <- list(
    x = growth$x[position, , drop = FALSE], z = growth$z[position, , drop = FALSE],
    y = growth$y[position] - growth$offset[position], unit = block$stacked$unit)
  persons <- kept[first, , drop = FALSE]
  rownames(persons) <- NULL
  survival <- .survmix_spec(
    survival_formula, persons, n_classes, family, common[[survival_name]], membership,
    "error", scale_shared = identical(variance[[survival_name]], "equal") &&
      !family %in% c("exponential", "cox", "discrete_survival"),
    min_variance = min_variance, joint = TRUE)
  survival$name <- survival_name
  list(growth = growth, block = block, survival = survival, n_classes = n_classes,
       n_units = n_units, unit_levels = unit_levels, unit_of_row = unit_of_row,
       kept_rows = kept_rows, id = id, outcome_names = outcomes, growth_name = growth_name,
       survival_name = survival_name, family = family, random = random,
       random_covariance = random_covariance, random_diagonal = random_diagonal,
       variance = variance, occasion_time = occasion_time, membership = membership,
       common = common,
       n_observations = growth$n, min_variance = min_variance)
}

#' Warn of the persons `missing = "omit"` left out of a joint model
#'
#' A person leaves the model, with the time and the event indicator, when
#' none of the person's rows has the repeated outcome with its predictors
#' (as in `lcmm::Jointlcmm()`), or when a variable of the person is missing.
#' Those without a measure are often the persons whose event came first, so
#' their number is reported, not only that of their rows.
#' @param ids The `id` column.
#' @param has_id,has_person,has_growth Per row: the id, the person's
#'   variables and the repeated outcome with its predictors are complete
#'   (each implies the one before).
#' @param growth_name,survival_name The names of the outcomes.
#' @return `NULL`, invisibly; warns `latents_rows_dropped`.
#' @noRd
.jsurv_warn_persons_dropped <- function(ids, has_id, has_person, has_growth, growth_name,
                                        survival_name) {
  all_persons <- unique(ids[has_id])
  dropped <- setdiff(all_persons, ids[has_growth])
  if (length(dropped) == 0L) return(invisible(NULL))
  # With the survival record complete on a row, only the repeated outcome
  # (or its predictors) kept the person out.
  unmeasured <- intersect(dropped, ids[has_person])
  warning(warningCondition(sprintf(paste(
    "%d of %d persons were left out of the model: %d have no complete row of %s",
    "(their time and event indicator of %s are complete and are not used) and %d",
    "lack the time, the event indicator, a predictor of the time or a membership",
    "covariate. Persons without a measure before their event are not missing at",
    "random; describe them before reading the classes."),
    length(dropped), length(all_persons), length(unmeasured), growth_name, survival_name,
    length(dropped) - length(unmeasured)),
    class = "latents_rows_dropped", call = NULL))
  invisible(NULL)
}

#' Where each parameter of a joint model sits in the packed vector
#'
#' In order: the trajectory coefficients of each class, those shared by the
#' classes, the residual standard deviations and the factor of the random
#' effects' covariance (`.mtraj_pack()`), then the packed vector of the
#' survival mixture (`.survmix_layout()`: its coefficients, scales, class
#' intercepts, the membership logits and last the Cox baseline jumps).
#' @param spec The specification (its survival part in any coordinates).
#' @return A list: `names`, the positions `beta` (terms by classes), `common`,
#'   `block` and `survival`, `n_structural` (all but the baseline jumps),
#'   `survival_layout`, and `lower` and `parscale` for the optimizer.
#' @noRd
.jsurv_layout <- function(spec) {
  k <- spec$n_classes
  growth <- spec$growth
  classes <- paste0("class_", seq_len(k))
  p <- ncol(growth$x)
  n_common <- ncol(growth$z)
  beta_names <- if (p == 0L) character() else
    as.vector(outer(colnames(growth$x), classes, function(term, class) {
      sprintf("%s:%s:%s", growth$name, class, term)
    }))
  common_names <- if (n_common == 0L) character() else
    sprintf("%s:common:%s", growth$name, colnames(growth$z))
  variances <- matrix(1, 1L, k)
  block_names <- names(.mtraj_pack(spec$block, .mtraj_start(spec$block, variances)))
  survival_layout <- .survmix_layout(spec$survival)
  structural <- seq_len(survival_layout$n_structural)
  survival_names <- survival_layout$names
  regression <- survival_layout$regression
  survival_names[regression] <- paste0(spec$survival$name, ":", survival_names[regression])
  n_growth <- length(beta_names) + length(common_names) + length(block_names)
  spread <- stats::sd(growth$y)
  spread <- if (is.finite(spread) && spread > 0) spread else 1
  root_mean_square <- function(design) {
    pmax(sqrt(colMeans(design^2)), .Machine$double.eps)
  }
  list(names = c(beta_names, common_names, block_names, survival_names),
       beta = matrix(seq_along(beta_names), p, k),
       common = length(beta_names) + seq_len(n_common),
       block = length(beta_names) + n_common + seq_along(block_names),
       survival = n_growth + seq_along(survival_names),
       n_growth = n_growth,
       n_structural = n_growth + length(structural),
       survival_layout = survival_layout,
       lower = c(rep(-Inf, length(beta_names) + n_common), .mtraj_lower(spec$block),
                 rep(-Inf, length(survival_names))),
       parscale = c(rep(spread / root_mean_square(growth$x), k),
                    spread / root_mean_square(growth$z), .mtraj_parscale(spec$block),
                    rep(1, length(survival_names))))
}

#' Packed vector to parameters
#' @param spec,layout The specification and its layout.
#' @param theta The packed vector.
#' @return A list: `beta` (trajectory terms by classes), `common`, `block`
#'   (`.mtraj_unpack()`) and `survival` (`.survmix_unpack()`).
#' @noRd
.jsurv_unpack <- function(spec, layout, theta) {
  theta <- unname(theta)
  list(beta = matrix(theta[layout$beta], nrow(layout$beta), ncol(layout$beta)),
       common = theta[layout$common],
       block = .mtraj_unpack(spec$block, theta[layout$block]),
       survival = .survmix_unpack(layout$survival_layout, theta[layout$survival]))
}

#' Parameters to the packed vector
#' @noRd
.jsurv_pack <- function(spec, layout, params) {
  stats::setNames(c(as.vector(params$beta), params$common,
                    .mtraj_pack(spec$block, params$block),
                    .survmix_pack(layout$survival_layout, params$survival)), layout$names)
}

#' Residuals of the repeated outcome, in the block's order
#' @param spec The specification.
#' @param params Parameters with `beta` and `common`.
#' @return Stacked rows by classes.
#' @noRd
.jsurv_residual <- function(spec, params) {
  stacked <- spec$growth$stacked
  shared <- if (ncol(stacked$z) > 0L) as.vector(stacked$z %*% params$common) else 0
  (stacked$y - shared) - stacked$x %*% params$beta
}

#' Derivatives of a weighted sum of the trajectory log densities
#'
#' @param spec The specification.
#' @param evaluation `.mtraj_evaluate(derivatives = TRUE)`.
#' @param weights Persons by classes.
#' @param per_person Whether to return the persons' terms, not their sum.
#' @return The gradient in the trajectory coordinates (coefficients, shared
#'   coefficients, block), or persons by those coordinates.
#' @noRd
.jsurv_growth_gradient <- function(spec, evaluation, weights, per_person = FALSE) {
  stacked <- spec$growth$stacked
  weighted <- evaluation$eta * weights[stacked$unit, , drop = FALSE]
  block <- .mtraj_scores(spec$block, evaluation, weights)
  if (!per_person) {
    return(c(as.vector(crossprod(stacked$x, weighted)),
             as.vector(crossprod(stacked$z, rowSums(weighted))), colSums(block)))
  }
  by_person <- function(values) {
    out <- matrix(0, spec$n_units, ncol(values))
    sums <- rowsum(values, stacked$unit)
    out[as.integer(rownames(sums)), ] <- sums
    out
  }
  cbind(do.call(cbind, lapply(seq_len(spec$n_classes), function(class) {
    by_person(stacked$x * weighted[, class])
  })), by_person(stacked$z * rowSums(weighted)), block)
}

#' Log likelihood of a joint model, with posteriors and derivatives
#'
#' @param spec The specification.
#' @param layout Its layout.
#' @param params The parameters.
#' @param derivatives `"none"`, `"gradient"` (of the log likelihood, packed
#'   order) or `"scores"` (per person).
#' @return A list: `log_likelihood` (per person), `posterior`, `prior`,
#'   `growth` and `survival` (the persons-by-classes log densities of the two
#'   parts), and the requested `gradient` or `scores`.
#' @noRd
.jsurv_evaluate <- function(spec, layout, params,
                            derivatives = c("none", "gradient", "scores")) {
  derivatives <- match.arg(derivatives)
  wanted <- !identical(derivatives, "none")
  survival_layout <- layout$survival_layout
  pieces <- .survmix_pieces(spec$survival, params$survival)
  log_prior <- .survmix_log_prior(spec$survival, params$survival)
  growth <- .mtraj_evaluate(spec$block, params$block, .jsurv_residual(spec, params), wanted)
  joint <- log_prior + pieces$log_density + growth$log_density
  top <- apply(joint, 1L, max)
  log_likelihood <- top + log(rowSums(exp(joint - top)))
  posterior <- exp(joint - log_likelihood)
  out <- list(log_likelihood = log_likelihood, posterior = posterior,
              prior = exp(log_prior), growth = growth$log_density,
              survival = pieces$log_density)
  if (!wanted || !all(is.finite(log_likelihood))) return(out)
  if (identical(derivatives, "gradient")) {
    out$gradient <- c(.jsurv_growth_gradient(spec, growth, posterior),
                      .survmix_gradient(spec$survival, survival_layout, pieces, posterior,
                                        out$prior))
  } else {
    out$scores <- cbind(.jsurv_growth_gradient(spec, growth, posterior, TRUE),
                        .survmix_scores(spec$survival, survival_layout, pieces, posterior,
                                        out$prior))
  }
  out
}

#' Minimize with L-BFGS-B in the layout's units
#'
#' A point where the objective is not finite is worth a large finite value,
#' so the line search backs away from it.
#' @param start The starting vector.
#' @param objective A function of the vector returning a list of `value` and
#'   `gradient` (of the function to minimize).
#' @param lower,parscale Bounds and typical magnitudes of the coordinates.
#' @param maxit Bound on the iterations.
#' @return `stats::optim()`'s result.
#' @noRd
.jsurv_minimize <- function(start, objective, lower, parscale, maxit) {
  state <- new.env(parent = emptyenv())
  evaluate <- function(theta) {
    if (!identical(state$at, theta)) {
      at <- objective(theta)
      usable <- is.finite(at$value) && all(is.finite(at$gradient))
      state$at <- theta
      state$value <- if (usable) at$value else 1e100
      state$gradient <- if (usable) at$gradient else numeric(length(theta))
    }
    state
  }
  stats::optim(pmax(start, lower), function(theta) evaluate(theta)$value,
               function(theta) evaluate(theta)$gradient, method = "L-BFGS-B",
               lower = lower,
               control = list(maxit = maxit, parscale = parscale, factr = 10, pgtol = 0,
                              lmm = 17L))
}

#' The trajectory part of one M-step
#'
#' A bounded quasi-Newton search on the weighted sum of the classes' marginal
#' log densities of the repeated outcome, from the current values; each step
#' increases it, so the generalized EM stays monotone.
#' @param weights Persons by classes: the posteriors.
#' @param steps Bound on the quasi-Newton iterations.
#' @return The updated parameters.
#' @noRd
.jsurv_growth_step <- function(spec, layout, params, weights, steps = 10L) {
  free <- seq_len(layout$n_growth)
  theta <- .jsurv_pack(spec, layout, params)
  read <- function(values) {
    list(beta = matrix(values[layout$beta], nrow(layout$beta), ncol(layout$beta)),
         common = values[layout$common],
         block = .mtraj_unpack(spec$block, values[layout$block]))
  }
  objective <- function(values) {
    moved <- read(values)
    evaluation <- .mtraj_evaluate(spec$block, moved$block, .jsurv_residual(spec, moved),
                                  TRUE)
    value <- -sum(.survmix_weighted(weights, evaluation$log_density)) / spec$n_units
    if (!is.finite(value)) return(list(value = value, gradient = NA_real_))
    list(value = value,
         gradient = -.jsurv_growth_gradient(spec, evaluation, weights) / spec$n_units)
  }
  fitted <- .jsurv_minimize(unname(theta[free]), objective, layout$lower[free],
                            layout$parscale[free], steps)
  moved <- read(fitted$par)
  params[c("beta", "common", "block")] <- moved[c("beta", "common", "block")]
  params
}

#' One M-step of the generalized EM
#' @param weights Persons by classes: the posteriors.
#' @return The updated parameters.
#' @noRd
.jsurv_m_step <- function(spec, layout, params, weights, steps = 10L) {
  params$survival <- .survmix_m_step(spec$survival, layout$survival_layout, params$survival,
                                     weights)
  .jsurv_growth_step(spec, layout, params, weights, steps)
}

#' Whether a point is degenerate
#'
#' The likelihood is not finite, a class has emptied, the scale of log time
#' of a class has collapsed, or a residual standard deviation of the repeated
#' outcome is on its floor (the likelihood is unbounded where a class closes
#' on a few persons' measures).
#' @param evaluation `.jsurv_evaluate()` at `params`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.jsurv_degenerate <- function(spec, layout, params, evaluation) {
  if (.survmix_degenerate(spec$survival, params$survival, evaluation)) return(TRUE)
  # Every residual variance: the outcome's, or each occasion's.
  log_sd <- 0.5 * log(vapply(params$block$sigma, function(matrix) min(diag(matrix)),
                             numeric(1)))
  any(log_sd <= spec$block$sigma_floor[[1L]] + 1e-8)
}

#' Run the generalized EM from given parameters
#' @return A list: `params`, `log_likelihood`, `iterations`, `em_converged`
#'   and `degenerate`.
#' @noRd
.jsurv_em <- function(spec, layout, params, max_iter, tol, iterations = 0L) {
  em_converged <- FALSE
  current <- .jsurv_evaluate(spec, layout, params)
  total <- sum(current$log_likelihood)
  degenerate <- .jsurv_degenerate(spec, layout, params, current)
  # EM is sequential: each iteration starts from the previous one's estimate.
  while (iterations < max_iter && !degenerate) {
    params <- .jsurv_m_step(spec, layout, params, current$posterior)
    iterations <- iterations + 1L
    current <- .jsurv_evaluate(spec, layout, params)
    previous <- total
    total <- sum(current$log_likelihood)
    degenerate <- .jsurv_degenerate(spec, layout, params, current)
    if (!degenerate && abs(total - previous) < tol * spec$n_units) {
      em_converged <- TRUE
      break
    }
  }
  list(params = params, log_likelihood = total, iterations = iterations,
       em_converged = em_converged, degenerate = degenerate)
}

#' The score per person that counts as stationary, in the optimizer's units
#' @noRd
.jsurv_score_tolerance <- 1e-5

#' The largest score per person at a point, in the optimizer's units
#'
#' A coordinate on its lower bound whose score points below the bound is not
#' counted: the point is the constrained maximum there.
#' @return A single number, `Inf` where the score is not finite.
#' @noRd
.jsurv_score <- function(spec, layout, params) {
  gradient <- .jsurv_evaluate(spec, layout, params, "gradient")$gradient
  if (is.null(gradient) || any(!is.finite(gradient))) return(Inf)
  theta <- .jsurv_pack(spec, layout, params)
  held <- theta <= layout$lower + 1e-8 & gradient <= 0
  max(abs(gradient * layout$parscale)[!held], 0) / spec$n_units
}

#' Quasi-Newton finish on the log likelihood itself
#'
#' From where the generalized EM stops, L-BFGS-B on the log likelihood with
#' its analytic gradient, restarted from its end point (at most twice) while
#' the score is above `.jsurv_score_tolerance`. A pass is kept only if the
#' log likelihood did not decrease and the point is not degenerate.
#' @return The EM result with `params` and `log_likelihood` updated, and
#'   `converged`, `stopped` and `score`.
#' @noRd
.jsurv_finish <- function(spec, layout, result, passes = 3L) {
  result$converged <- FALSE
  result$stopped <- FALSE
  result$score <- NA_real_
  if (result$degenerate) return(result)
  objective <- function(theta) {
    at <- .jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, theta), "gradient")
    list(value = -sum(at$log_likelihood) / spec$n_units,
         gradient = if (is.null(at$gradient)) NA_real_ else -at$gradient / spec$n_units)
  }
  stopped <- result$em_converged
  pass <- 0L
  # Sequential: each pass starts where the last one ended.
  while (pass < passes) {
    pass <- pass + 1L
    fitted <- .jsurv_minimize(unname(.jsurv_pack(spec, layout, result$params)), objective,
                              layout$lower, layout$parscale, 1000L)
    value <- -fitted$value * spec$n_units
    params <- .jsurv_unpack(spec, layout, fitted$par)
    kept <- is.finite(value) && value >= result$log_likelihood &&
      !.jsurv_degenerate(spec, layout, params, .jsurv_evaluate(spec, layout, params))
    if (!kept) break
    result$params <- params
    result$log_likelihood <- value
    stopped <- fitted$convergence == 0L
    if (stopped && .jsurv_score(spec, layout, params) <= .jsurv_score_tolerance) break
  }
  result$score <- .jsurv_score(spec, layout, result$params)
  result$stopped <- stopped
  result$converged <- stopped && result$score <= .jsurv_score_tolerance
  result
}

#' One-class parameters, repeated over the classes
#'
#' The trajectory by least squares and then the one-class linear mixed model;
#' the survival regression by the one-regression start of the survival
#' mixtures.
#' @return A parameter list with identical classes.
#' @noRd
.jsurv_initial <- function(spec, layout) {
  k <- spec$n_classes
  stacked <- spec$growth$stacked
  design <- cbind(stacked$x, stacked$z)
  coefficients <- qr.coef(qr(design), stacked$y)
  coefficients[is.na(coefficients)] <- 0
  own <- seq_len(ncol(stacked$x))
  residual_variance <- max(mean((stacked$y - as.vector(design %*% coefficients))^2),
                           spec$growth$min_variance * 10)
  params <- list(beta = matrix(coefficients[own], length(own), k),
                 common = unname(coefficients[-own]),
                 block = .mtraj_start(spec$block, matrix(residual_variance, 1L, k)),
                 survival = .survmix_initial(spec$survival, layout$survival_layout))
  params$block <- .mtraj_unpack(spec$block, .mtraj_pack(spec$block, params$block))
  .jsurv_growth_step(spec, layout, params, matrix(1 / k, spec$n_units, k), steps = 200L)
}

#' What the starts split the persons on
#'
#' Per person, standardized: the mean residual of the repeated outcome under
#' the one-class model (`level`), the slope of the person's residuals on the
#' second column of the trajectory design, where there is one (`slope`), and
#' the residual of the one-class survival regression (`survival`).
#' @return A persons-by-criteria matrix with named columns.
#' @noRd
.jsurv_criteria <- function(spec, params) {
  stacked <- spec$growth$stacked
  residual <- .jsurv_residual(spec, params)[, 1L]
  standardize <- function(values) {
    spread <- stats::sd(values)
    if (is.finite(spread) && spread > 0) (values - mean(values)) / spread else
      numeric(length(values))
  }
  level <- as.vector(tapply(residual, stacked$unit, mean))
  moving <- which(colnames(stacked$x) != "(Intercept)")
  slope <- if (length(moving) > 0L) {
    time <- stacked$x[, moving[[1L]]]
    centred <- time - stats::ave(time, stacked$unit)
    products <- as.vector(tapply(centred * residual, stacked$unit, sum))
    squares <- as.vector(tapply(centred^2, stacked$unit, sum))
    ifelse(squares > 0, products / pmax(squares, .Machine$double.xmin), 0)
  }
  cbind(level = standardize(level), slope = if (!is.null(slope)) standardize(slope),
        survival = standardize(.survmix_residuals(spec$survival, params$survival)))
}

#' Starting class weights of one start
#'
#' @param criteria `.jsurv_criteria()`.
#' @param kind A column of `criteria` (classes are its quantile groups),
#'   `"noisy"` (the quantile groups of a random combination of the criteria
#'   with noise) or `"random"` (a random partition).
#' @return Persons by classes; each row 0.9 on its class.
#' @noRd
.jsurv_start_weights <- function(spec, criteria, kind) {
  k <- spec$n_classes
  n <- spec$n_units
  if (k == 1L) return(matrix(1, n, 1L))
  class <- if (identical(kind, "random")) {
    sample(rep_len(seq_len(k), n))
  } else {
    values <- if (identical(kind, "noisy")) {
      as.vector(criteria %*% stats::rnorm(ncol(criteria))) +
        stats::rnorm(n, sd = stats::runif(1L, 0.3, 1.5))
    } else criteria[, kind]
    ranked <- rank(values, ties.method = "first")
    sample(k)[pmin(k, 1L + floor(k * (ranked - 1) / n))]
  }
  weights <- matrix(0.1 / (k - 1L), n, k)
  weights[cbind(seq_len(n), class)] <- 0.9
  weights
}

#' Relabel the classes by decreasing size
#'
#' The order of the survival mixtures (`.survmix_order_classes()`: by size,
#' ties by the first survival coefficient; kept as it is with a membership
#' offset), applied to both parts.
#' @param params Parameters.
#' @param posterior Persons by classes.
#' @return `params`, classes permuted.
#' @noRd
.jsurv_order_classes <- function(spec, params, posterior) {
  survival <- spec$survival
  if (spec$n_classes == 1L || any((survival$z_offset %||% 0) != 0)) return(params)
  tie_break <- if (nrow(params$survival$beta) > 0L) params$survival$beta[1L, ] else
    params$survival$alpha
  order <- order(-round(colSums(posterior), 8), tie_break)
  params$survival <- .survmix_order_classes(survival, params$survival, posterior)
  params$beta <- params$beta[, order, drop = FALSE]
  params$block <- lapply(params$block, function(per_class) per_class[order])
  params
}

#' Coordinates at a boundary of the parameter space
#'
#' Those of the survival mixtures (a class without an event of its own, a
#' slope running off with a flat likelihood), judged on the joint log
#' likelihood, and a random effect's factor on its floor (a variance
#' estimated at zero, or a singular covariance matrix).
#' @param evaluation `.jsurv_evaluate()` at `params`.
#' @return The positions of those coordinates in the packed vector.
#' @noRd
.jsurv_boundary <- function(spec, layout, params, evaluation) {
  total_at <- function(moved) {
    at <- params
    at$survival <- moved
    sum(.jsurv_evaluate(spec, layout, at)$log_likelihood)
  }
  of_survival <- .survmix_boundary(spec$survival, layout$survival_layout, params$survival,
                                   evaluation, total_at)
  theta <- .jsurv_pack(spec, layout, params)
  on_floor <- which(is.finite(layout$lower) & theta <= layout$lower + 1e-6)
  sort(unique(c(on_floor, layout$survival[of_survival])))
}

#' Parameters in the caller's coordinates
#' @param spec The working specification (survival part standardized).
#' @return `params` with the survival part carried back.
#' @noRd
.jsurv_raw_params <- function(spec, params) {
  params$survival <- .survmix_raw_params(spec$survival, params$survival)
  params
}

#' The affine map from the working packed vector to the caller's
#'
#' The identity on the trajectory coordinates, the survival mixtures' map on
#' the rest.
#' @return A square matrix named by the packed vector.
#' @noRd
.jsurv_raw_map <- function(spec, layout) {
  map <- diag(length(layout$names))
  map[layout$survival, layout$survival] <- .survmix_raw_map(spec$survival,
                                                           layout$survival_layout)
  dimnames(map) <- list(layout$names, layout$names)
  map
}

#' A joint model's replicate start: EM from the full-sample estimates
#'
#' The trajectory part is fitted in the caller's coordinates and its
#' estimates are taken as they are; the survival part's are carried to the
#' replicate's standardized coordinates (`.survmix_estimates_start()`).
#' @param spec The replicate's specification, its survival part standardized.
#' @param layout Its layout.
#' @param max_iter,tol The EM controls of the screening run.
#' @return The screened EM run from the estimates, or `NULL`: outside a
#'   replicate's fit, for a model that is not the fit's, and where the run
#'   from the estimates degenerates; the replicate then has the starts of
#'   the fit.
#' @noRd
.jsurv_replicate_start <- function(spec, layout, max_iter, tol) {
  fit <- .latents_replicate_warm("latents_joint_survival")
  if (is.null(fit) || is.null(fit$params)) return(NULL)
  run <- tryCatch({
    growth <- seq_len(layout$n_growth)
    stopifnot(identical(layout$names[growth], fit$layout$names[seq_len(fit$layout$n_growth)]))
    params <- fit$params
    params$survival <- .survmix_estimates_start(
      spec$survival, layout$survival_layout, fit$spec$survival,
      fit$layout$survival_layout, fit$params$survival, function(survival) {
        params$survival <- survival
        .jsurv_evaluate(spec, layout, params)$posterior
      })
    stopifnot(all(is.finite(.jsurv_pack(spec, layout, params))))
    .jsurv_em(spec, layout, params, max_iter, tol)
  }, error = \(condition) NULL)
  if (is.null(run) || run$degenerate || !is.finite(run$log_likelihood)) return(NULL)
  .latents_replicate_taken()
  run
}

#' Fit a joint model from several starts
#'
#' The survival part is computed in the standardized coordinates of the
#' survival mixtures and reported in the caller's. Every start runs a short
#' generalized EM; the three best run on (at most 200 iterations) and are
#' finished by quasi-Newton. `"informed"` adds the starts whose classes are
#' the quantile groups of the persons' level, slope and survival residual
#' under the one-class model; the random starts alternate between noisy
#' combinations of those and random partitions.
#' @param spec The specification, in the caller's coordinates.
#' @return The fit list, without its class.
#' @noRd
.jsurv_fit <- function(spec, n_starts, max_iter, tol, select_start, search) {
  raw <- spec
  spec$survival <- .survmix_standardize(raw$survival)
  layout <- .jsurv_layout(spec)
  initial <- .jsurv_initial(spec, layout)
  criteria <- .jsurv_criteria(spec, initial)
  single <- spec$n_classes == 1L
  screen_iter <- min(max_iter, 20L)
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R).
  warm <- .jsurv_replicate_start(spec, layout, screen_iter, tol)
  kinds <- if (!is.null(warm)) "estimates" else if (single) "level" else c(
    if (identical(search, "informed") || n_starts == 0L) colnames(criteria),
    rep_len(c("noisy", "random"), n_starts))
  screened <- if (!is.null(warm)) list(warm) else lapply(kinds, function(kind) {
    weights <- .jsurv_start_weights(spec, criteria, kind)
    params <- .jsurv_m_step(spec, layout, initial, weights, steps = 30L)
    .jsurv_em(spec, layout, params, screen_iter, tol)
  })
  finite_value <- function(runs) {
    vapply(runs, function(run) if (run$degenerate) -Inf else run$log_likelihood,
           numeric(1))
  }
  em_converged <- vapply(screened, `[[`, logical(1), "em_converged")
  finalists <- .survmix_finalists(finite_value(screened), em_converged, select_start)
  if (length(finalists) == 0L) {
    stop(errorCondition(paste(
      "Every start degenerated: a class emptied, or a residual variance or the",
      "scale of log time collapsed. Fit fewer classes, share the variances",
      "(`variance = \"equal\"`) or give more starts."),
      class = "latents_no_valid_start", call = NULL))
  }
  complete <- function(run) {
    if (!run$em_converged && !run$degenerate) {
      run <- .jsurv_em(spec, layout, run$params, min(max_iter, 200L), tol, run$iterations)
    }
    .jsurv_finish(spec, layout, run)
  }
  runs <- lapply(screened, function(run) {
    c(run, list(converged = FALSE, score = NA_real_, stopped = FALSE))
  })
  runs[finalists] <- lapply(screened[finalists], complete)
  completed <- finalists
  none_converged <- function() {
    !any(vapply(runs[completed], function(run) run$converged && !run$degenerate,
                logical(1)))
  }
  if (identical(select_start, "converged") && none_converged()) {
    others <- setdiff(which(is.finite(finite_value(screened))), finalists)
    runs[others] <- lapply(screened[others], complete)
    completed <- c(finalists, others)
  }
  value <- finite_value(runs)
  degenerate <- vapply(runs, `[[`, logical(1), "degenerate")
  converged <- vapply(runs, `[[`, logical(1), "converged") & !degenerate
  eligible <- completed[is.finite(value[completed])]
  if (length(eligible) == 0L) {
    stop(errorCondition(
      "Every start degenerated on the way to convergence; give more starts.",
      class = "latents_no_valid_start", call = NULL))
  }
  selected <- eligible[[.multilpa_select_start(value[eligible], converged[eligible],
                                               select_start, tie = tol * spec$n_units)]]
  is_completed <- seq_along(runs) %in% completed & !degenerate
  starts <- data.frame(
    start = seq_along(runs), kind = kinds, log_likelihood = ifelse(degenerate, NA, value),
    converged = converged,
    iterations = vapply(runs, `[[`, integer(1), "iterations"),
    stage = ifelse(is_completed, "completed", "screened"),
    degenerate = degenerate,
    selected = seq_along(runs) == selected, stringsAsFactors = FALSE)
  best <- runs[[selected]]
  if (any(degenerate)) {
    .multilpa_notice(sprintf(paste(
      "%d of %d starts degenerated (an empty class or a collapsed variance or",
      "scale) and were set aside."), sum(degenerate), length(runs)),
      "latents_degenerate_start")
  }
  if (!best$converged) {
    warning(warningCondition(sprintf(paste(
      "The selected start did not converge: after %d EM iterations, %s. Raise",
      "`max_iter` or give more starts."), best$iterations,
      if (isTRUE(best$stopped)) sprintf(paste(
        "the largest score per person in the optimizer's units is %.2g, above",
        "%.0e"), best$score, .jsurv_score_tolerance) else
        "the quasi-Newton search was still improving the likelihood at its bound"),
      class = "latents_unconverged", call = NULL))
  }
  # A fit started from estimates keeps the order of their classes.
  params <- if (!is.null(warm)) best$params else .jsurv_order_classes(
    spec, best$params, .jsurv_evaluate(spec, layout, best$params)$posterior)
  evaluation <- .jsurv_evaluate(spec, layout, params, "gradient")
  boundary <- .jsurv_boundary(spec, layout, params, evaluation)
  of_random <- intersect(boundary, layout$block)
  if (length(of_random) > 0L) {
    warning(warningCondition(sprintf(paste(
      "%s on the lower bound: a random effect's variance is estimated at zero, or",
      "the random effects' covariance matrix is singular. Those coordinates have",
      "no standard error; consider fewer random effects or `random_diagonal`."),
      paste(paste(sprintf("`%s`", layout$names[of_random]), collapse = ", "),
            if (length(of_random) > 1L) "are" else "is")),
      class = "latents_random_boundary", call = NULL))
  }
  of_survival <- setdiff(boundary, of_random)
  if (length(of_survival) > 0L) {
    warning(warningCondition(sprintf(paste(
      "%s at a boundary: a class has no event of its own, or a coefficient runs",
      "off with a flat likelihood. The estimates shown are where the search",
      "stopped, not a maximum; they have no standard error, interval or test."),
      paste(paste(sprintf("`%s`", layout$names[of_survival]), collapse = ", "),
            if (length(of_survival) > 1L) "are" else "is")),
      class = "latents_boundary_fit", call = NULL))
  }
  replicated <- .survmix_replicated(value, selected, is_completed, spec$n_units)
  list(spec = raw, layout = layout, params = .jsurv_raw_params(spec, params),
       working = list(spec = spec, params = params, map = .jsurv_raw_map(spec, layout)),
       log_likelihood = sum(evaluation$log_likelihood),
       n_parameters = layout$n_structural,
       posterior = evaluation$posterior, prior = evaluation$prior,
       converged = best$converged, iterations = best$iterations,
       score_norm = .jsurv_score(spec, layout, params),
       boundary = layout$names[boundary], starts = starts,
       n_best_replicated = sum(replicated))
}

#' Covariance of the estimates of a joint model
#'
#' The observed information is the negative Jacobian of the analytic score,
#' by central differences with steps in the optimizer's units, in every
#' parameter (the Cox baseline jumps included, as for the survival mixtures);
#' it is inverted in the working coordinates and carried to the caller's by
#' the exact linear map between the two. The robust covariance is the
#' sandwich with the persons' scores, the OPG the inverse cross-product of
#' the scores (refused for the Cox model). Coordinates at a boundary are
#' held: the others' covariance is that of the model with them fixed.
#' @param fit The fit.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list: `theta` and `vcov` (the structural parameters),
#'   `full_theta` and `full_vcov` (with the baseline), `working` (estimates
#'   and covariance in working coordinates, with the `map`), `vcov_type` and
#'   `score_norm`.
#' @noRd
.jsurv_inference <- function(fit, vcov_type = c("observed", "robust", "opg")) {
  vcov_type <- match.arg(vcov_type)
  spec <- fit$working$spec
  layout <- fit$layout
  .survmix_refuse_opg(spec$family, vcov_type)
  working <- .jsurv_pack(spec, layout, fit$working$params)
  theta <- .jsurv_pack(fit$spec, layout, fit$params)
  total <- function(point) {
    .jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, point), "gradient")$gradient
  }
  structural <- seq_len(layout$n_structural)
  free <- which(!layout$names %in% fit$boundary)
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(spec$n_units, length(intersect(free, structural)),
                               "A robust covariance", unit = "persons")
  }
  scores <- if (!identical(vcov_type, "observed")) {
    .jsurv_evaluate(spec, layout, fit$working$params, "scores")$scores[, free,
                                                                       drop = FALSE]
  }
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    .inference_score_information(function(point) {
      at <- working
      at[free] <- point
      total(at)[free]
    }, working[free], 1e-5, scheme = "central", h_rule = "scaled",
    scale = layout$parscale[free])
  inverse <- .mixture_invert(information)
  if (identical(vcov_type, "robust") && !anyNA(inverse)) {
    inverse <- .inference_sandwich(inverse, crossprod(scores), spec$n_units)
  }
  map <- fit$working$map
  full_vcov <- map[, free, drop = FALSE] %*% inverse %*% t(map[, free, drop = FALSE])
  held <- rowSums(abs(map[, -free, drop = FALSE])) > 0
  if (length(free) == length(working)) held[] <- FALSE
  full_vcov[held, ] <- NA_real_
  full_vcov[, held] <- NA_real_
  dimnames(full_vcov) <- list(names(theta), names(theta))
  working_vcov <- matrix(NA_real_, length(working), length(working))
  working_vcov[free, free] <- inverse
  list(theta = theta[structural], vcov = full_vcov[structural, structural, drop = FALSE],
       full_theta = theta, full_vcov = full_vcov, vcov_type = vcov_type,
       working = list(theta = working, vcov = working_vcov, map = map),
       score_norm = fit$score_norm)
}
