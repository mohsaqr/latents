# Tables, printing and plots of the joint latent class model of a trajectory
# and a time to an event (R/joint-survival.R).

#' Joint latent class models of a trajectory and a time to an event
#'
#' `mixture_regression()` with a list of two formulas, one of them with a
#' `Surv(time, event)` outcome, fits a joint latent class model: a growth
#' mixture of a repeated Gaussian outcome and a survival mixture of a time
#' to an event with right censoring, with one class variable. Given the
#' class, the trajectory and the time are independent, so the classes carry
#' the whole association between them (Lin et al., 2002; Proust-Lima et al.,
#' 2014). It is the model of `lcmm::Jointlcmm()` and of a Mplus growth
#' mixture with a `SURVIVAL` outcome.
#'
#' @details
#' `data` is in long form, one row per measurement, and `id` names the
#' persons (`class_level = "group"`); the time to the event, its indicator
#' (1 or `TRUE` for an event, 0 or `FALSE` for a right-censored time), the
#' predictors of the time and the `membership` covariates are repeated on
#' every row of a person. Within class \eqn{k},
#' \deqn{y_{ij} = x_{ij}'\beta_k + c_{ij}'\beta_c + z_{ij}'b_i + e_{ij},
#'   \quad b_i \sim N(0, G_k), \quad e_{ij} \sim N(0, \sigma_k^2),}{y_ij =
#'   x_ij' beta_k + c_ij' beta_c + z_ij' b_i + e_ij, b_i ~ N(0, G_k), e_ij ~
#'   N(0, sigma_k^2),}
#' with `z` the design of `random` (none without it), and the time follows
#' the survival regression of the class, exactly as in the survival mixtures
#' (see [survival-mixtures]): `"weibull"` (the default), `"exponential"`,
#' `"lognormal"` or `"loglogistic"`, in the accelerated failure time
#' parametrization, or `"cox"`, a non-parametric baseline hazard shared by
#' the classes with a class intercept (hazards proportional between the
#' classes) and class-specific log hazard ratios. The Weibull, exponential
#' and Cox hazards are proportional in the predictors within a class;
#' `get_results(fit, "hazard_ratios")` has them. `family` is the family of
#' the time, or one family per outcome (the repeated outcome's is
#' `"gaussian"`).
#'
#' `family = "discrete_survival"` takes a discrete time instead, the number
#' of the period (1, 2, ...) of the event or of the censoring: growth
#' trajectory classes that predict a discrete-time event (Muthen & Masyn,
#' 2005; Mplus User's Guide example 8.16). The hazard of period \eqn{j} in
#' class \eqn{k} is \deqn{\mathrm{logit}\, h_{kj}(x) = \tau_j + \alpha_k +
#' x'\beta_k,}{logit h_kj(x) = tau_j + alpha_k + x' beta_k,} one logit per
#' period shared by the classes, a class intercept (class 1 the reference)
#' and class-specific log odds ratios of the predictors (proportional odds).
#' An event must be observed in every period. Mplus writes the same model
#' with a factor measured by the period indicators at loadings one: its
#' thresholds are \eqn{-(\tau_j + \alpha_K)}{-(tau_j + alpha_K)} and the
#' factor's mean in class \eqn{k} is \eqn{\alpha_k - \alpha_K}{alpha_k -
#' alpha_K}, \eqn{K} its last class. The period logits are parameters of the
#' model, counted in `n_parameters` and reported with their standard errors
#' by `coef()` and `vcov()` (`event:period:1`, ...) and in the `"baseline"`
#' table.
#'
#' `common`, given as a list named by outcome, shares coefficients between
#' the classes; `variance`, named by outcome, shares the residual variance of
#' the repeated outcome and the scale of log time (`c(score = "equal", event
#' = "varying")`), and `c(score = "occasion")` (or `"occasion_by_class"`)
#' gives each occasion of the repeated outcome its own residual variance, as
#' in a growth mixture (the occasions are the values of `residual_time`, by
#' default the time variable of `random`, which it needs);
#' `random_covariance = "equal"` shares \eqn{G}, and
#' `random_diagonal` leaves out the covariances. Class membership is a
#' multinomial logit in the `membership` covariates, class 1 the reference;
#' classes are numbered by decreasing size.
#'
#' @section lcmm's parameters:
#' `lcmm::Jointlcmm(hazard = "Weibull", logscale = TRUE)` writes the
#' cumulative hazard of class \eqn{k} as \eqn{\exp(w_{1k})\, t^{\exp(w_{2k})}
#' \exp(x'\delta_k)}{exp(w1k) t^exp(w2k) exp(x' delta_k)}. With latents'
#' intercept \eqn{\beta_{0k}}{beta_0k}, coefficients \eqn{\beta_k}{beta_k}
#' and scale \eqn{\sigma_k}{sigma_k} of log time, \eqn{w_{2k} = -\log
#' \sigma_k}{w2k = -log sigma_k}, \eqn{w_{1k} = -\beta_{0k} / \sigma_k}{w1k =
#' -beta_0k / sigma_k} and \eqn{\delta_k = -\beta_k / \sigma_k}{delta_k =
#' -beta_k / sigma_k} (the `"hazard_ratios"` table, on the log scale). With
#' `logscale = FALSE` lcmm's parameters are the square roots of
#' \eqn{\exp(w_{1k} / \exp(w_{2k}))}{exp(w1k / exp(w2k))} and of the shape
#' \eqn{\exp(w_{2k})}{exp(w2k)}. lcmm's membership logits take the last class
#' as the reference, and it reports the Cholesky factor of \eqn{G}.
#'
#' @section Estimation:
#' The log likelihood is the sum over persons of the log of the mixture of
#' the classes' joint densities, the random effects integrated in closed
#' form. A generalized EM over the classes (the survival part by the M-step
#' of the survival mixtures, with the Cox baseline profiled out; the
#' trajectory part by a bounded quasi-Newton search) runs 20 iterations from
#' every start; the three best run on (200 iterations at most) and are
#' finished by a quasi-Newton search on the log likelihood itself with its
#' analytic gradient. The starts split the persons at the quantiles of their
#' level, their slope and their survival residual under the one-class model
#' (`search = "informed"`), and `n_starts` more at noisy combinations of
#' those and at random. A start has converged when the search stopped by its
#' own rule and no coordinate of the score per person, in the optimizer's
#' units, exceeds 1e-5. A start in which a class empties, or a residual
#' variance or the scale of log time falls to its floor (`min_variance`),
#' is set aside. Standard errors come from the observed information (the
#' numerical Jacobian of the analytic score; the Cox baseline jumps are
#' parameters of it) or, with `vcov_type = "robust"`, the sandwich with the
#' persons' scores. The Cox log likelihood is that of the step-function
#' baseline, and the baseline jumps are not counted in `n_parameters`, as
#' for the survival mixtures. A Cox fit's log likelihood, AIC, BIC and the
#' other criteria are therefore not comparable with those of a parametric
#' family (the two likelihoods are on different measures of the time, and
#' the Cox baseline is not counted): compare Cox fits with Cox fits, and
#' parametric fits with parametric fits.
#'
#' @section Tables:
#' `get_results()` returns one tidy data frame per name: `"coefficients"`
#' (one row per outcome, class and term: `estimate`, `std_error`,
#' `statistic`, `p_value`, `conf_low`, `conf_high`; the time's coefficients
#' are of log time, or log hazard ratios for `"cox"`), `"residual"` (the
#' residual standard deviations), `"random"` (variances, covariances and
#' correlations of the random effects), `"scales"`, `"hazard_ratios"`,
#' `"time_ratios"`, `"survival"` (each class's survival function at the
#' predictors' means, `times =` choosing the times), `"baseline"` (Cox: the
#' jumps of the baseline hazard; discrete time: the logit, the hazard and the
#' survival function of class 1 in each period),
#' `"trajectories"` (each class's mean trajectory over the time variable,
#' `time =` naming it), `"classes"`, `"membership"`, `"fit"`,
#' `"assignments"` (one row per person) and `"starts"`. `print()`,
#' `summary()`, `as.data.frame()` (the coefficients), `coef()`, `vcov()`,
#' `confint()`, `logLik()`, `nobs()` (persons) and [label_profiles()] apply;
#' `plot()` draws the class trajectories and the class survival curves side
#' by side. `predict()` and `simulate()` are not implemented
#' (`latents_unsupported_prediction`, `latents_unsupported_simulation`),
#' and [enumerate_regressions()] and [compare_models()] do not take a joint
#' model (`latents_bad_argument`): fit each number of classes and read
#' `get_results(fit, "fit")`.
#'
#' @section Conditions:
#' Errors: `latents_bad_argument` for a list without exactly one repeated
#' Gaussian outcome and one `Surv()` outcome, for `class_level` other than
#' `"group"`, and for the arguments the joint model does not take
#' (`weights`, `cluster`, `known_class`, `constraints`,
#' `residual_correlation`, `n_group_classes` other than 1 and those of
#' other families); `latents_bad_data` when the time, its indicator, a
#' predictor of the time or a membership covariate varies within a person;
#' `latents_missing_data`; `latents_not_identified` for random effects the
#' design cannot separate; `latents_no_valid_start` when every start
#' degenerates. Warnings: `latents_rows_dropped` when `missing = "omit"`
#' leaves out persons (a person without a complete row of the repeated
#' outcome leaves with the time and its indicator; the warning counts
#' them); `latents_unconverged`; `latents_random_boundary`
#' when a random effect's variance is estimated at zero or their covariance
#' matrix is singular; `latents_boundary_fit` when a class has no event of
#' its own or a coefficient of the time runs off. The coordinates concerned
#' have no standard error.
#'
#' @return A fit of class `latents_joint_survival`.
#'
#' @references
#' Muthen, B., & Masyn, K. (2005). Discrete-time survival mixture analysis.
#' Journal of Educational and Behavioral Statistics, 30(1), 27-58.
#'
#' Lin, H., Turnbull, B. W., McCulloch, C. E., & Slate, E. H. (2002). Latent
#' class models for joint analysis of longitudinal biomarker and event
#' process data: application to longitudinal prostate-specific antigen
#' readings and prostate cancer. Journal of the American Statistical
#' Association, 97(457), 53-65.
#'
#' Proust-Lima, C., Sene, M., Taylor, J. M. G., & Jacqmin-Gadda, H. (2014).
#' Joint latent class models for longitudinal and time-to-event data: a
#' review. Statistical Methods in Medical Research, 23(1), 74-90.
#'
#' Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended
#' mixed models using latent classes and latent processes: the R package
#' lcmm. Journal of Statistical Software, 78(2), 1-56.
#'
#' @seealso [mixture_regression()] for the arguments; [survival-mixtures]
#'   for the survival regressions; [three_step()] for a time to an event as
#'   a distal outcome of classes fitted without it.
#' @examples
#' \donttest{
#' set.seed(1)
#' fast <- rbinom(150, 1, 0.4)
#' years <- rweibull(150, shape = 2, scale = exp(2 - fast))
#' visit <- rep(0:3, 150)
#' quick <- rep(fast, each = 4)
#' followed <- data.frame(
#'   person = rep(seq_len(150), each = 4), visit = visit,
#'   years = rep(pmin(years, 6), each = 4),
#'   died = rep(as.numeric(years <= 6), each = 4),
#'   score = 10 + 2 * quick - (0.2 + quick) * visit +
#'     rep(rnorm(150), each = 4) + rnorm(600))
#' fit <- mixture_regression(
#'   list(score = score ~ visit, event = Surv(years, died) ~ 1),
#'   data = followed, n_classes = 2, family = "weibull", id = "person",
#'   class_level = "group", random = "intercept", n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "survival", times = c(1, 3, 5))
#' get_results(fit, "trajectories")
#' }
#' @name joint-survival
NULL

utils::globalVariables(c("value", "panel"))

#' The fit's survival part as a survival mixture
#'
#' A list with the fields the tables of the survival mixtures read, so that
#' the scales, hazard ratios, time ratios, survival curves, baseline and
#' membership logits are computed by the same functions.
#' @param x The fit.
#' @param inference The joint inference, or `NULL`.
#' @return A list shaped as a `latents_survival_mixture` fit.
#' @noRd
.jsurv_survival_view <- function(x, inference = NULL) {
  layout <- x$layout
  survival_layout <- layout$survival_layout
  at <- layout$survival
  structural <- at[seq_len(survival_layout$n_structural)]
  rename <- function(values) stats::setNames(unname(values), survival_layout$names)
  view <- list(spec = x$spec$survival, layout = survival_layout,
               params = x$params$survival, posterior = x$posterior, prior = x$prior,
               log_likelihood = x$log_likelihood, n_parameters = x$n_parameters,
               converged = x$converged, iterations = x$iterations, starts = x$starts,
               n_best_replicated = x$n_best_replicated,
               boundary = survival_layout$names[match(x$boundary, layout$names[at],
                                                      nomatch = 0L)],
               labelling = x$labelling)
  if (is.null(inference)) return(view)
  block <- function(matrix, index) {
    out <- matrix[index, index, drop = FALSE]
    dimnames(out) <- list(survival_layout$names[seq_along(index)],
                          survival_layout$names[seq_along(index)])
    out
  }
  view$inference <- list(
    theta = rename(inference$full_theta[at])[seq_along(structural)],
    vcov = block(inference$full_vcov, structural),
    full_theta = rename(inference$full_theta[at]), full_vcov = block(inference$full_vcov, at),
    vcov_type = inference$vcov_type,
    working = list(theta = rename(inference$working$theta[at]),
                   vcov = block(inference$working$vcov, at),
                   map = inference$working$map[at, at, drop = FALSE]))
  view
}

#' The table names of a joint model
#' @param x The fit.
#' @noRd
.jsurv_tables <- function(x) {
  aft <- identical(x$spec$survival$type, "aft")
  family <- x$spec$family
  c("coefficients", "residual", if (x$spec$block$n_random > 0L) "random",
    if (aft && !identical(family, "exponential")) "scales",
    if (identical(family, "cox") || family %in% c("exponential", "weibull"))
      "hazard_ratios",
    if (aft) "time_ratios", "survival", if (!aft) "baseline", "trajectories",
    "classes", "membership", "fit", "assignments", "starts")
}

#' Inference at the requested covariance type, reusing the stored one
#' @noRd
.jsurv_resolve_inference <- function(x, vcov_type = NULL) {
  if (is.null(vcov_type)) return(x$inference %||% .jsurv_inference(x, "observed"))
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(x$inference$vcov_type, vcov_type)) return(x$inference)
  .jsurv_inference(x, vcov_type)
}

#' Coefficients of both outcomes
#' @noRd
.jsurv_coefficient_table <- function(x, level, inference) {
  layout <- x$layout
  growth <- x$spec$growth
  k <- x$spec$n_classes
  position <- c(as.vector(layout$beta), layout$common)
  std_error <- sqrt(pmax(diag(inference$vcov)[position], 0))
  trajectory <- cbind(
    data.frame(outcome = rep(growth$name, length(position)),
               class = c(rep(paste0("class_", seq_len(k)), each = nrow(layout$beta)),
                         rep("common", length(layout$common))),
               term = c(rep(colnames(growth$x), k), colnames(growth$z)),
               stringsAsFactors = FALSE),
    .inference_wald(unname(inference$theta[position]), unname(std_error), level))
  view <- .jsurv_survival_view(x, inference)
  time <- cbind(outcome = rep(x$spec$survival_name, 1L),
                .survmix_coefficient_table(view, level, view$inference),
                stringsAsFactors = FALSE)
  out <- rbind(trajectory, time)
  rownames(out) <- NULL
  out
}

#' The natural covariance quantities of the block, with delta-method errors
#' @param kind `"residual"` or `"random"`.
#' @noRd
.jsurv_block_table <- function(x, level, inference, kind) {
  layout <- x$layout
  natural <- .mtraj_natural(x$spec$block)
  at <- layout$block
  theta <- unname(inference$theta[at])
  vcov <- inference$vcov[at, at, drop = FALSE]
  known <- is.finite(diag(vcov))
  vcov[!is.finite(vcov)] <- 0
  jacobian <- .inference_numeric_jacobian(natural$value, theta,
                                          scale = sqrt(pmax(diag(vcov), 0)))
  std_error <- .inference_delta_se(jacobian, vcov)
  std_error[as.vector(abs(jacobian[, !known, drop = FALSE]) %*% rep(1, sum(!known))) > 0] <-
    NA_real_
  wald <- .inference_wald(natural$value(theta), std_error, level)
  rows <- natural$table$block == kind
  columns <- if (identical(kind, "residual")) {
    c("outcome", "class", if (!all(is.na(natural$table$occasion[rows]))) "occasion",
      "parameter")
  } else c("class", "parameter", "term", "with_term")
  out <- cbind(natural$table[rows, columns, drop = FALSE],
               wald[rows, c("estimate", "std_error", "conf_low", "conf_high"), drop = FALSE])
  rownames(out) <- NULL
  out
}

#' Trajectory table: each class's mean of the repeated outcome over time
#'
#' The other numeric predictors are held at their means and factors at their
#' first level; the random effects are at their mean, zero.
#' @param time `NULL` for the first numeric predictor, or a variable name.
#' @noRd
.jsurv_trajectory_table <- function(x, level, inference, time = NULL, n_points = 60L) {
  growth <- x$spec$growth
  predictors <- all.vars(stats::delete.response(growth$terms))
  numeric_predictors <- predictors[vapply(predictors, function(name) {
    is.numeric(growth$model_data[[name]])
  }, logical(1))]
  time <- time %||% numeric_predictors[1L]
  if (is.null(time) || is.na(time) || !is.character(time) || length(time) != 1L ||
      !time %in% numeric_predictors) {
    stop(errorCondition(paste(
      "`time` must name a numeric predictor of the repeated outcome to draw the",
      "trajectories along."), class = "latents_bad_argument", call = NULL))
  }
  observed <- sort(unique(growth$model_data[[time]]))
  grid <- if (length(observed) <= n_points) observed else
    seq(min(observed), max(observed), length.out = n_points)
  at <- .mixture_prediction_regression(growth, .mixture_typical_rows(
    growth$model_data[predictors], time, grid), FALSE)
  k <- x$spec$n_classes
  layout <- x$layout
  both <- cbind(at$x, at$z)
  critical <- .inference_critical(level, "one_minus")
  tables <- lapply(seq_len(k), function(class) {
    position <- c(layout$beta[, class], layout$common)
    estimate <- as.vector(both %*% inference$theta[position]) + at$offset
    covariance <- inference$vcov[position, position, drop = FALSE]
    std_error <- sqrt(pmax(rowSums((both %*% covariance) * both), 0))
    data.frame(outcome = growth$name, class = paste0("class_", class), time = grid,
               estimate = estimate, std_error = std_error,
               conf_low = estimate - critical * std_error,
               conf_high = estimate + critical * std_error, stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, tables)
  names(table)[names(table) == "time"] <- time
  rownames(table) <- NULL
  table
}

#' Fit statistics
#' @noRd
.jsurv_fit_table <- function(x) {
  spec <- x$spec
  n <- spec$n_units
  posterior <- x$posterior
  uncertainty <- -sum(ifelse(posterior > 0, posterior * log(posterior), 0))
  deviance <- -2 * x$log_likelihood
  out <- data.frame(
    family = sprintf("gaussian, %s", spec$family), n_classes = spec$n_classes,
    n_persons = n, n_observations = spec$n_observations,
    n_events = spec$survival$n_events, log_likelihood = x$log_likelihood,
    n_parameters = x$n_parameters, aic = deviance + 2 * x$n_parameters,
    bic = deviance + log(n) * x$n_parameters,
    sabic = deviance + log((n + 2) / 24) * x$n_parameters,
    icl = deviance + log(n) * x$n_parameters + 2 * uncertainty,
    entropy = if (spec$n_classes > 1L) 1 - uncertainty / (n * log(spec$n_classes)) else
      NA_real_,
    smallest_share = min(colMeans(posterior)), converged = x$converged,
    iterations = x$iterations, n_starts = nrow(x$starts),
    n_best_replicated = x$n_best_replicated, boundary = length(x$boundary) > 0L,
    vcov_type = x$inference$vcov_type %||% "none", stringsAsFactors = FALSE)
  if (identical(spec$family, "cox")) out$n_event_times <- spec$survival$n_event_times
  if (identical(spec$family, "discrete_survival")) {
    out$n_periods <- spec$survival$n_event_times
  }
  out
}

#' Most likely class of every person
#' @noRd
.jsurv_assignment_table <- function(x) {
  spec <- x$spec
  posterior <- x$posterior
  colnames(posterior) <- paste0("probability_class_", seq_len(spec$n_classes))
  class <- max.col(posterior, ties.method = "first")
  name <- if (spec$id %in% c("class", "posterior", colnames(posterior)))
    paste0("id_", spec$id) else spec$id
  cbind(stats::setNames(data.frame(spec$unit_levels), name), class = class,
        posterior = posterior[cbind(seq_len(nrow(posterior)), class)],
        as.data.frame(posterior))
}

#' One table of a joint model, with its printed layout
#' @noRd
.jsurv_table <- function(x, what, level = 0.95, vcov_type = NULL, times = NULL,
                         time = NULL) {
  needs_inference <- !what %in% c("baseline", "classes", "fit", "assignments", "starts")
  inference <- if (needs_inference) .jsurv_resolve_inference(x, vcov_type)
  view <- .jsurv_survival_view(x, inference)
  of_survival <- what %in% c("scales", "hazard_ratios", "time_ratios", "survival",
                             "baseline", "classes", "membership")
  if (of_survival) {
    table <- switch(what,
      scales = .survmix_scale_table(view, level, view$inference),
      hazard_ratios = .survmix_hazard_table(view, level, view$inference),
      time_ratios = .survmix_time_table(view, level, view$inference),
      survival = .survmix_survival_table(view, level, view$inference, times),
      baseline = .survmix_baseline_table(view),
      classes = .survmix_class_table(view),
      membership = .survmix_membership_table(view, level, view$inference))
    return(.survmix_present(table, what, level, view))
  }
  percent <- format(100 * level)
  column <- .latents_column
  interval <- column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"), "ci",
                     "estimate")
  table <- switch(what,
    coefficients = .jsurv_coefficient_table(x, level, inference),
    residual = .jsurv_block_table(x, level, inference, "residual"),
    random = .jsurv_block_table(x, level, inference, "random"),
    trajectories = .jsurv_trajectory_table(x, level, inference, time),
    fit = .jsurv_fit_table(x),
    assignments = .jsurv_assignment_table(x),
    starts = x$starts)
  plan <- switch(what,
    coefficients = list(
      title = sprintf("Coefficients (%s%% CI)", percent),
      display = list(column("Outcome", "outcome", "label"), column("Class", "class", "label"),
                     column("Term", "term", "label"), column("Estimate", "estimate"),
                     interval, column("p", "p_value", "p"))),
    residual = list(
      title = sprintf("Residual standard deviation (%s%% CI)", percent),
      display = c(list(column("Outcome", "outcome", "label"),
                       column("Class", "class", "label")),
                  if ("occasion" %in% names(table))
                    list(column("Occasion", "occasion", "label")),
                  list(column("Estimate", "estimate"), interval))),
    random = list(
      title = sprintf("Random effects (%s%% CI)", percent),
      display = list(column("Class", "class", "label"),
                     column("Parameter", "parameter", "label"),
                     column("Term", "term", "label"), column("With", "with_term", "label"),
                     column("Estimate", "estimate"), interval)),
    trajectories = list(
      title = sprintf("Class trajectories (%s%% CI)", percent),
      display = c(list(column("Outcome", "outcome", "label"),
                       column("Class", "class", "label")),
                  lapply(setdiff(names(table), c("outcome", "class", "estimate", "std_error",
                                                 "conf_low", "conf_high")),
                         function(time) column(time, time)),
                  list(column("Estimate", "estimate"), interval))),
    fit = list(title = "Model fit", display = NULL),
    assignments = list(title = "Class assignments", display = NULL),
    starts = list(title = "Starts", display = NULL))
  .latents_table(table, level, plan$title, plan$display)
}

#' Tables of a joint model of a trajectory and a time to an event
#'
#' @param x A `latents_joint_survival` fit.
#' @param what The table (see [joint-survival]), or `"all"`.
#' @param level Confidence level.
#' @param vcov_type `NULL` for the covariance stored with the fit, or
#'   `"observed"`, `"robust"` or `"opg"`.
#' @param times For `"survival"`: the times of the curves.
#' @param time For `"trajectories"`: the time variable.
#' @param ... Unused.
#' @return A data frame (a list of them for `"all"`).
#' @noRd
#' @export
get_results.latents_joint_survival <- function(x, what = "coefficients", level = 0.95,
                                               vcov_type = NULL, times = NULL, time = NULL,
                                               ...) {
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "A joint model's tables take `level`, `vcov_type`, `times` and `time`."))
  what <- .multilpa_match_table(what, .jsurv_tables(x))
  .mixture_require_level(level)
  if (identical(what, "all")) {
    tables <- .jsurv_tables(x)
    return(.latents_relabel(stats::setNames(lapply(tables, function(table) {
      .jsurv_table(x, table, level, vcov_type, times, time)
    }), tables), x))
  }
  .latents_relabel(.jsurv_table(x, what, level, vcov_type, times, time), x, what)
}

#' @noRd
#' @param row.names,optional Unused; for the generic.
#' @export
as.data.frame.latents_joint_survival <- function(x, row.names = NULL, optional = FALSE,
                                                 ...) {
  .latents_unrounded(get_results.latents_joint_survival(x, "coefficients", ...))
}

#' @noRd
#' @export
print.latents_joint_survival <- function(x, digits = 4L, ...) {
  fit <- .jsurv_fit_table(x)
  spec <- x$spec
  cat(sprintf("Joint latent class model: %d class%s\n", fit$n_classes,
              if (fit$n_classes == 1L) "" else "es"))
  cat(sprintf("  %s: %s%s\n", spec$growth_name,
              paste(deparse(spec$growth$formula), collapse = " "),
              if (is.null(spec$random)) "" else
                sprintf(", random %s", paste(deparse(spec$random), collapse = " "))))
  cat(sprintf("  %s: %s (%s)\n", spec$survival_name,
              paste(deparse(spec$survival$formula), collapse = " "),
              .survmix_describe(spec$survival)))
  cat(sprintf("%d persons, %d measurements, %d events | log likelihood %.4f | BIC %.2f%s\n",
              fit$n_persons, fit$n_observations, fit$n_events, fit$log_likelihood, fit$bic,
              if (fit$n_classes > 1L) sprintf(" | entropy %.3f", fit$entropy) else ""))
  cat(sprintf("Converged: %s | iterations: %d | best likelihood reached by %d of %d starts\n",
              fit$converged, fit$iterations, fit$n_best_replicated, fit$n_starts))
  cat("\n")
  print(get_results(x, "classes"))
  cat("\n")
  print(get_results(x, "coefficients"))
  cat("\nEvery table: get_results(x, \"<name>\"), e.g.",
      paste(sprintf("\"%s\"", utils::head(setdiff(.jsurv_tables(x),
                                                  c("coefficients", "classes")), 4L)),
            collapse = ", "), "\n")
  invisible(x)
}

#' @noRd
#' @param object A `latents_joint_survival` fit.
#' @export
summary.latents_joint_survival <- function(object, level = 0.95, vcov_type = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "summary()",
                                   "It takes `level` and `vcov_type`.")
  .mixture_require_level(level)
  tables <- setdiff(.jsurv_tables(object),
                    c("survival", "baseline", "assignments", "starts", "time_ratios",
                      "trajectories"))
  tables <- c("fit", "classes", setdiff(tables, c("fit", "classes")))
  structure(.latents_relabel(stats::setNames(lapply(tables, function(table) {
    .jsurv_table(object, table, level, vcov_type)
  }), tables), object), class = "summary_latents_joint_survival")
}

#' @noRd
#' @export
print.summary_latents_joint_survival <- function(x, ...) {
  invisible(lapply(x, function(table) {
    print(table)
    cat("\n")
  }))
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_joint_survival <- function(x, what = "coefficients", ...) {
  .mixture_summary_results(x, what, list(...))
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_joint_survival <- function(x, row.names = NULL,
                                                         optional = FALSE, ...) {
  .mixture_summary_results(x, "coefficients", list(...), "as.data.frame()")
}

#' @noRd
#' @export
coef.latents_joint_survival <- function(object, ...) {
  .jsurv_pack(object$spec, object$layout, object$params)[seq_len(
    object$layout$n_structural)]
}

#' @noRd
#' @param type As `vcov_type`.
#' @export
vcov.latents_joint_survival <- function(object, type = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  .jsurv_resolve_inference(object, type)$vcov
}

#' @noRd
#' @param parm Parameter names or positions; all by default.
#' @export
confint.latents_joint_survival <- function(object, parm, level = 0.95, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()", paste(
    "It uses the covariance stored with the fit; for another, use",
    "get_results(x, \"coefficients\", vcov_type = )."))
  .mixture_require_level(level)
  inference <- .jsurv_resolve_inference(object)
  table <- .inference_wald(unname(inference$theta),
                           sqrt(pmax(diag(inference$vcov), 0)), level)
  out <- data.frame(parameter = names(inference$theta),
                    table[c("estimate", "conf_low", "conf_high")],
                    stringsAsFactors = FALSE)
  if (missing(parm)) return(out)
  out <- out[.mixture_confint_rows(parm, names(inference$theta)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
#' @export
logLik.latents_joint_survival <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$spec$n_units,
            class = "logLik")
}

#' @noRd
#' @export
nobs.latents_joint_survival <- function(object, ...) object$spec$n_units

#' Predictions of a joint model are not implemented
#'
#' @param object A `latents_joint_survival` fit.
#' @param ... Unused.
#' @return Nothing: raises `latents_unsupported_prediction`.
#' @noRd
#' @export
predict.latents_joint_survival <- function(object, ...) {
  stop(errorCondition(paste(
    "predict() is not implemented for a joint model of a trajectory and a time to",
    "an event. The fitted persons' classes and posterior probabilities are",
    "get_results(x, \"assignments\"); the class trajectories and survival curves",
    "are get_results(x, \"trajectories\") and get_results(x, \"survival\", times = )."),
    class = "latents_unsupported_prediction", call = NULL))
}

#' Simulation from a joint model is not implemented
#'
#' @param object A `latents_joint_survival` fit.
#' @param nsim,seed,... Unused.
#' @return Nothing: raises `latents_unsupported_simulation`.
#' @noRd
#' @export
simulate.latents_joint_survival <- function(object, nsim = 1, seed = NULL, ...) {
  stop(errorCondition(paste(
    "simulate() is not implemented for a joint model of a trajectory and a time",
    "to an event: a draw needs a censoring distribution and measurement times",
    "that stop at the event, which the model does not describe."),
    class = "latents_unsupported_simulation", call = NULL))
}

#' Plot of a joint model: class trajectories and class survival curves
#'
#' Two panels with the classes in the same colour and line type: each
#' class's mean trajectory of the repeated outcome over its time variable,
#' and each class's survival function at the predictors' means (a Cox curve
#' as the step function it is), both with their confidence bands.
#' @param x A `latents_joint_survival` fit.
#' @param time The time variable of the trajectories; the first numeric
#'   predictor by default.
#' @param times The times of the survival curves.
#' @param level Confidence level of the bands.
#' @param main,subtitle Titles; defaults describe the view.
#' @param ... Unused.
#' @return A ggplot object.
#' @noRd
#' @export
plot.latents_joint_survival <- function(x, time = NULL, times = NULL, level = 0.95,
                                        main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  .mixture_require_level(level)
  key <- .survmix_class_key(x)
  plain <- .latents_unlabelled(x)
  inference <- .jsurv_resolve_inference(plain)
  trajectories <- .jsurv_trajectory_table(plain, level, inference, time)
  time_name <- setdiff(names(trajectories), c("outcome", "class", "estimate", "std_error",
                                              "conf_low", "conf_high"))
  view <- .jsurv_survival_view(plain, inference)
  # A step function: the Cox curve, and the discrete-time one.
  cox <- x$spec$family %in% c("cox", "discrete_survival")
  if (cox && !is.null(times)) {
    events <- x$spec$survival$event_times
    times <- sort(unique(c(times, events[events >= min(times) & events <= max(times)])))
  }
  survival <- as.data.frame(.survmix_survival_table(view, level, view$inference, times))
  if (cox) survival <- .survmix_stairs(survival)
  panels <- c(sprintf("%s over %s", x$spec$growth_name, time_name),
              sprintf("Survival (%s) over %s", x$spec$survival_name,
                      x$spec$survival$time_name))
  table <- rbind(
    data.frame(panel = panels[[1L]], class = trajectories$class,
               time = trajectories[[time_name]], value = trajectories$estimate,
               conf_low = trajectories$conf_low, conf_high = trajectories$conf_high,
               stringsAsFactors = FALSE),
    data.frame(panel = panels[[2L]], class = survival$class, time = survival$time,
               value = survival$survival, conf_low = survival$conf_low,
               conf_high = survival$conf_high, stringsAsFactors = FALSE))
  table$panel <- factor(table$panel, levels = panels)
  table$class_label <- key$label[match(table$class, key$class)]
  banded <- table[!is.na(table$conf_low) & !is.na(table$conf_high), , drop = FALSE]
  ggplot2::ggplot(table, ggplot2::aes(time, value, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_ribbon(data = banded,
                         ggplot2::aes(ymin = conf_low, ymax = conf_high, fill = class_label),
                         alpha = 0.15, colour = NA) +
    # The rows are in drawing order (the staircase of a Cox curve repeats times).
    ggplot2::geom_path(linewidth = 0.9) +
    ggplot2::facet_wrap(ggplot2::vars(panel), scales = "free") +
    utils::head(.growth_scales(key, legend = TRUE), 3L) +
    ggplot2::labs(x = NULL, y = NULL, colour = "Class", linetype = "Class",
                  fill = "Class") +
    .gg_titles(main, subtitle, "Class trajectories and survival curves",
               sprintf(paste("Mean trajectory and survival function of each class at the",
                             "predictors' means, %s%% bands"), format(100 * level))) +
    ggplot2::theme_minimal(base_size = 12)
}
