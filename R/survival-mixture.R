# Mixtures of survival regressions with right censoring, fitted through
# mixture_regression(family = ): accelerated failure time models
# ("exponential", "weibull", "lognormal", "loglogistic") and the Cox model with
# a non-parametric baseline hazard ("cox") or a piecewise-constant one
# ("piecewise_exponential"). The discrete-time model
# ("discrete_survival") is in survival-mixture-discrete.R, the tables and S3
# methods in survival-mixture-methods.R.
#
# Model. Each person belongs to one of K classes with probability
# pi_k(z) (a multinomial logit in the membership covariates, class 1 the
# reference) and has, within class k,
#   AFT:  log T = x'beta_k + sigma_k e,   e standard extreme value (minimum),
#         normal or logistic; sigma = 1 for the exponential;
#   Cox:  hazard h_k(t | x) = h0(t) exp(alpha_k + x'beta_k), alpha_1 = 0: the
#         classes' hazards are proportional, and the cumulative baseline is a
#         step function with one jump per distinct event time (Breslow, 1972;
#         Johansen, 1983). A separate non-parametric baseline per class is not
#         offered: with the survival time as the only outcome its likelihood
#         is maximized by giving each event time's jump to one class, which
#         classifies the events perfectly and estimates nothing.
#   Piecewise exponential: the same hazard with h0(t) constant between the
#         cut points given in `breaks`, h0(t) = h_j for a_{j-1} < t <= a_j
#         (a_0 = 0, the last interval open-ended): one free hazard per interval,
#         shared by the classes (Friedman, 1982; Mplus `SURVIVAL = t (...)`
#         with `BASEHAZARD = ON`; Latent GOLD `exponential upper = (...)`).
#         The cumulative baseline at t is the sum over the intervals of h_j
#         times the time spent in interval j, so the Cox code applies with the
#         indicator "at risk at event time j" replaced by that exposure.
# A right-censored time contributes its class survival function, an event its
# class density (AFT) or the baseline jump (Cox) or hazard (piecewise) times
# the relative hazard and the survival function.

#' Survival families of mixture_regression()
#' @return Their names.
#' @noRd
.survmix_families <- function() {
  c("exponential", "weibull", "lognormal", "loglogistic", "cox", "discrete_survival",
    "piecewise_exponential")
}

#' Whether a specification has a baseline hazard with parameters of its own
#'
#' The Cox model (a jump per event time) and the piecewise exponential (a
#' hazard per interval): relative hazards `exp(alpha_k + x'beta_k)` on a
#' baseline shared by the classes.
#' @param spec The specification.
#' @noRd
.survmix_has_baseline <- function(spec) spec$type %in% c("cox", "piecewise")

#' Refuse `breaks` outside the piecewise exponential family
#' @param breaks The caller's `breaks`.
#' @param family The caller's `family`, unmatched.
#' @param choices Every family of mixture_regression().
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.survmix_breaks_scope <- function(breaks, family, choices) {
  if (is.null(breaks)) return(invisible(NULL))
  matched <- tryCatch(.survmix_match_family(family, choices), error = function(e) NA)
  if (identical(matched, "piecewise_exponential")) return(invisible(NULL))
  stop(errorCondition(paste(
    "`breaks` gives the cut points of the baseline hazard of",
    "`family = \"piecewise_exponential\"` and applies to no other family."),
    class = "latents_bad_argument", call = NULL))
}

#' Validate the cut points of a piecewise-constant baseline hazard
#' @param breaks `NULL` (one interval: a constant baseline hazard) or the
#'   interior cut points.
#' @return The cut points, a numeric vector (empty for `NULL`);
#'   `latents_bad_argument` otherwise.
#' @noRd
.survmix_check_breaks <- function(breaks) {
  if (is.null(breaks)) return(numeric())
  .latents_require(
    "`breaks` must be NULL or positive finite numbers in increasing order, without repeats" =
      is.numeric(breaks) && length(breaks) >= 1L && all(is.finite(breaks)) &&
      all(breaks > 0) && all(diff(breaks) > 0))
  as.numeric(breaks)
}

#' Interval and time at risk per interval of a piecewise-constant baseline
#'
#' Interval `j` is `(a_{j-1}, a_j]` with `a_0 = 0` and the last one
#' open-ended: a time equal to a cut point belongs to the interval it ends.
#' @param time Positive times.
#' @param breaks The interior cut points.
#' @return A list: `interval` (of each time) and `exposure` (times by
#'   intervals: the time spent in each interval up to `time`).
#' @noRd
.survmix_exposure <- function(time, breaks) {
  lower <- c(0, breaks)
  upper <- c(breaks, Inf)
  exposure <- vapply(seq_along(lower), function(j) {
    pmax(pmin(time, upper[[j]]) - lower[[j]], 0)
  }, numeric(length(time)))
  list(interval = findInterval(time, breaks, left.open = TRUE) + 1L,
       exposure = matrix(exposure, length(time), length(lower)))
}

#' Cumulative baseline hazard of every row at its time
#' @param spec The specification.
#' @param hazard Baseline parameters by classes: jumps (Cox) or hazards
#'   (piecewise exponential).
#' @return Rows by classes.
#' @noRd
.survmix_cumulative_baseline <- function(spec, hazard) {
  if (identical(spec$type, "piecewise")) return(spec$exposure %*% hazard)
  cumulative <- rbind(0, matrix(apply(hazard, 2L, cumsum), nrow(hazard)))
  cumulative[spec$last_index + 1L, , drop = FALSE]
}

#' Risk totals of the baseline parameters
#'
#' Row `j` is the sum of `values` over the rows at risk at the `j`-th event
#' time (Cox), or the sum of `values` times the time each row spent in
#' interval `j` (piecewise exponential).
#' @param values A rows-by-classes matrix.
#' @return A baseline-parameters-by-classes matrix.
#' @noRd
.survmix_risk_totals <- function(spec, values) {
  if (identical(spec$type, "piecewise")) return(crossprod(spec$exposure, values))
  .survmix_risk_sums(values, spec$last_index, spec$n_event_times)
}

#' Match `family`, keeping the abbreviations of the earlier families
#'
#' Partial matching against all the families would make an abbreviation that
#' was unique before the survival families ambiguous (`"c"` named
#' `"censored_normal"` and now also begins `"cox"`). The value is matched
#' among the earlier families first and, failing that, among all of them.
#' `"beta"` came after them too (`"b"` named `"binomial"`).
#' @param family The caller's value.
#' @param choices Every family of mixture_regression(), in its formal's order.
#' @return The family's full name; `latents_bad_argument` otherwise.
#' @noRd
.survmix_match_family <- function(family, choices) {
  earlier <- setdiff(choices, c(.survmix_families(), "beta"))
  single <- is.character(family) && length(family) == 1L && !is.na(family)
  if (single && !is.na(pmatch(family, earlier))) return(earlier[[pmatch(family, earlier)]])
  .latents_match_arg(family, choices, "family")
}

#' Whether a family is an accelerated failure time model
#' @param family A family name.
#' @noRd
.survmix_is_aft <- function(family) {
  family %in% c("exponential", "weibull", "lognormal", "loglogistic")
}

#' Refuse the arguments a survival mixture does not take
#' @param given Names of the arguments the caller gave.
#' @param allowed Names this family takes.
#' @param family The family, for the message.
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.survmix_refuse_arguments <- function(given, allowed, family) {
  refused <- setdiff(given, c("formula", "data", "n_classes", "family", allowed))
  if (length(refused) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "%s not available with `family = \"%s\"`. A survival mixture takes %s."),
    paste(paste(sprintf("`%s`", refused), collapse = ", "),
          if (length(refused) > 1L) "are" else "is"),
    family, paste(sprintf("`%s`", allowed), collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Read `Surv(time, event)` from the left-hand side of a formula
#'
#' The call is read here, so the survival package is not needed: the first
#' argument is the time, the second the event indicator (`TRUE` or 1 for an
#' event, `FALSE` or 0 for a right-censored time). Left truncation and
#' interval censoring (`Surv(start, stop, event)`, `type =`) are refused.
#' @param formula The model formula.
#' @param data The data frame.
#' @return A list: `time`, `status` (0/1, `NA` kept), `time_name`,
#'   `event_name`; `latents_bad_argument` or `latents_bad_data` otherwise.
#' @noRd
.survmix_response <- function(formula, data) {
  refuse <- function(message, class = "latents_bad_argument") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  outcome <- formula[[2L]]
  is_surv <- is.call(outcome) &&
    (identical(outcome[[1L]], quote(Surv)) || identical(outcome[[1L]], quote(survival::Surv)))
  if (!is_surv) {
    refuse(paste(
      "A survival family needs the outcome as `Surv(time, event)`, for example",
      "`Surv(months, died) ~ age`: the time, then 1 (or TRUE) for an event and",
      "0 (or FALSE) for a right-censored time."))
  }
  # `Surv(time, event)` matched by position or by name; anything else (a
  # third argument, `type =`) does not match and is refused.
  parts <- tryCatch(as.list(match.call(function(time, event) NULL, outcome))[-1L],
                    error = function(e) list())
  if (!all(c("time", "event") %in% names(parts))) {
    refuse(paste(
      "`Surv()` must have two arguments here, the time and the event indicator.",
      "Delayed entry, interval censoring and `type =` are not supported."))
  }
  time_part <- parts$time
  event_part <- parts$event
  frame <- environment(formula) %||% baseenv()
  # A name that is neither a column nor visible from the formula is a data
  # error of the call, reported as one (base R's "object not found" has no class).
  evaluate <- function(part) {
    tryCatch(eval(part, data, frame), error = function(e) {
      refuse(sprintf("`%s` in `Surv()` could not be evaluated in `data`: %s",
                     paste(deparse(part), collapse = ""), conditionMessage(e)),
             "latents_bad_data")
    })
  }
  time <- evaluate(time_part)
  event <- evaluate(event_part)
  if (!is.numeric(time) || length(time) != nrow(data)) {
    refuse("The time in `Surv()` must be a numeric column of `data`.", "latents_bad_data")
  }
  coded <- is.logical(event) ||
    (is.numeric(event) && all(event[!is.na(event)] %in% c(0, 1)))
  if (!coded || length(event) != nrow(data)) {
    refuse(paste(
      "The event indicator in `Surv()` must be logical or coded 0 (censored)",
      "and 1 (event)."), "latents_bad_data")
  }
  list(time = as.numeric(time), status = as.numeric(event),
       time_name = paste(deparse(time_part), collapse = ""),
       event_name = paste(deparse(event_part), collapse = ""))
}

#' Refuse the outer-product covariance of a Cox mixture
#'
#' With one baseline jump per event time, the cross-product of the rows'
#' scores has about as many columns as rows and is not an information matrix.
#' @return `NULL`, invisibly, or `latents_unsupported_inference`.
#' @noRd
.survmix_refuse_opg <- function(family, vcov_type) {
  if (!identical(vcov_type, "opg") || !identical(family, "cox")) return(invisible(NULL))
  stop(errorCondition(paste(
    "`vcov_type = \"opg\"` is not available for a Cox mixture, whose baseline",
    "hazard has a parameter per event time; use \"observed\" or \"robust\"."),
    class = c("latents_unsupported_inference", "latents_bad_argument"), call = NULL))
}

#' Validate the scalar controls of a survival mixture
#' @noRd
.survmix_check_controls <- function(n_classes, n_starts, max_iter, tol, seed,
                                    min_variance) {
  whole <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value >= 0 &&
      value == floor(value) && value <= .Machine$integer.max
  }
  .latents_require(
    "`n_classes` must be a single positive integer" = .mixture_is_count(n_classes),
    "`n_starts` must be a single non-negative integer" = whole(n_starts),
    "`max_iter` must be a single non-negative integer" = whole(max_iter),
    "`tol` must be a single positive number" =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0,
    "`min_variance` must be a single positive number" =
      is.numeric(min_variance) && length(min_variance) == 1L &&
      is.finite(min_variance) && min_variance > 0,
    "`seed` must be NULL or a single number" =
      is.null(seed) || (is.numeric(seed) && length(seed) == 1L))
  .multilpa_check_seed(seed)
  invisible(NULL)
}

#' Fit a survival mixture from the arguments of mixture_regression()
#'
#' @param formula,data,n_classes,family As given to [mixture_regression()].
#' @param arguments The other arguments of the call, evaluated, by name.
#' @param given Names of the arguments the caller gave.
#' @param call The call, stored with the fit.
#' @return A `latents_survival_mixture` fit, or a `latents_discrete_survival`
#'   fit for the discrete-time family.
#' @noRd
.survmix_entry <- function(formula, data, n_classes, family, arguments, given, call) {
  .latents_check_data_frame(data)
  .latents_require(
    "`formula` must be a two-sided formula" =
      inherits(formula, "formula") && length(formula) == 3L,
    "`data` must be a data frame" = is.data.frame(data))
  if (identical(family, "discrete_survival")) {
    return(.survmix_discrete(formula, data, n_classes, arguments, given, call))
  }
  shaped <- .survmix_is_aft(family) && !identical(family, "exponential")
  allowed <- c("common", "membership", "n_starts", "max_iter", "tol", "seed", "missing",
               "select_start", "vcov_type", "search",
               if (shaped) c("variance", "min_variance"),
               if (identical(family, "piecewise_exponential")) "breaks")
  .survmix_refuse_arguments(given, allowed, family)
  # An argument the caller left out takes this family's default, the first
  # choice (the formal's default lists the other families' choices too).
  choose <- function(name, choices) {
    if (name %in% given) .latents_match_arg(arguments[[name]], choices, name) else
      choices[[1L]]
  }
  variance <- choose("variance", c("varying", "equal"))
  missing <- choose("missing", c("error", "omit"))
  select_start <- choose("select_start", c("likelihood", "converged"))
  vcov_type <- choose("vcov_type", c("observed", "robust", "opg", "none"))
  search <- choose("search", c("informed", "random"))
  .survmix_refuse_opg(family, vcov_type)
  .survmix_check_controls(n_classes, arguments$n_starts, arguments$max_iter,
                          arguments$tol, arguments$seed, arguments$min_variance)
  common <- .mixture_as_formula(arguments$common, "common")
  membership <- .mixture_as_formula(arguments$membership, "membership")
  .latents_require(
    "`common` must be NULL, variable names or a one-sided formula" =
      is.null(common) || (inherits(common, "formula") && length(common) == 2L),
    "`membership` must be variable names or a one-sided formula" =
      inherits(membership, "formula") && length(membership) == 2L)
  spec <- .survmix_spec(formula, data, as.integer(n_classes), family, common, membership,
                        missing, scale_shared = identical(variance, "equal"),
                        min_variance = arguments$min_variance,
                        breaks = if (identical(family, "piecewise_exponential")) {
                          .survmix_check_breaks(arguments$breaks)
                        })
  fit <- .mixture_with_seed(arguments$seed, .survmix_fit(
    spec, as.integer(arguments$n_starts), as.integer(arguments$max_iter), arguments$tol,
    select_start, search))
  fit$call <- call
  fit$settings <- list(n_starts = as.integer(arguments$n_starts),
                       max_iter = as.integer(arguments$max_iter), tol = arguments$tol,
                       min_variance = arguments$min_variance, seed = arguments$seed,
                       select_start = select_start, search = search)
  class(fit) <- "latents_survival_mixture"
  if (!identical(vcov_type, "none")) fit$inference <- .survmix_inference(fit, vcov_type)
  fit
}

#' The predictor side of a survival formula
#'
#' `.` stands for every column of `data` except those named in `Surv()`, as
#' in the survival package: the terms are expanded with the response still in
#' place, which is what leaves its variables out.
#' @param formula The model formula.
#' @param data The data frame.
#' @return A one-sided formula in the environment of `formula`.
#' @noRd
.survmix_predictors <- function(formula, data) {
  expanded <- tryCatch(stats::terms(formula, data = data), error = function(e) {
    stop(errorCondition(sprintf("`formula` could not be read: %s", conditionMessage(e)),
                        class = "latents_bad_argument", call = NULL))
  })
  predictors <- stats::formula(stats::delete.response(expanded))
  environment(predictors) <- environment(formula) %||% baseenv()
  predictors
}

#' Model frame of one side of a survival mixture, with classed refusals
#' @param side A one-sided formula.
#' @param data The rows.
#' @param na_action `stats::na.pass` to find the complete rows, or
#'   `stats::na.fail` on those rows.
#' @return The model frame; `latents_bad_data` when a variable is absent.
#' @noRd
.survmix_frame <- function(side, data, na_action) {
  tryCatch(stats::model.frame(side, data, na.action = na_action,
                              drop.unused.levels = TRUE),
           error = function(e) {
             stop(errorCondition(sprintf(
               "The variables of `%s` could not be evaluated in `data`: %s",
               paste(deparse(side), collapse = " "), conditionMessage(e)),
               class = "latents_bad_data", call = NULL))
           })
}

#' Build the specification of a continuous-time survival mixture
#'
#' One complete-case pass over the time, the event indicator and every
#' variable of the model, then the designs. An accelerated failure time model
#' keeps the intercept of `formula`; the Cox model has none (its level is the
#' baseline hazard), and the distinct event times index the baseline's jumps.
#' Offsets of `formula` and of `membership` are kept and enter the linear
#' predictor and the class logits (of every class but the first).
#' @param scale_shared Whether the classes share the scale of log time.
#' @param min_variance Floor on a class's squared scale, as a fraction of the
#'   variance of the log event times.
#' @param joint Whether the time is one outcome of a joint model, whose other
#'   outcome identifies the classes of a Cox model without predictors.
#' @param breaks The interior cut points of a piecewise-constant baseline
#'   hazard (`family = "piecewise_exponential"`), `NULL` for the other
#'   families. For that family `event_index` is the interval of each event,
#'   `n_event_times` the number of intervals, and `exposure` (rows by
#'   intervals) the time each row spent in each interval.
#' @return The specification list.
#' @noRd
.survmix_spec <- function(formula, data, n_classes, family, common, membership, missing,
                          scale_shared, min_variance, joint = FALSE, breaks = NULL) {
  refuse <- function(message, class = "latents_bad_data") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  response <- .survmix_response(formula, data)
  predictors <- .survmix_predictors(formula, data)
  frames <- lapply(list(predictors, membership), .survmix_frame, data = data,
                   na_action = stats::na.pass)
  complete <- !is.na(response$time) & !is.na(response$status) &
    stats::complete.cases(frames[[1L]]) & stats::complete.cases(frames[[2L]])
  if (!all(complete)) {
    if (identical(missing, "error")) {
      refuse(sprintf(paste(
        "%d rows have a missing value in the time, the event indicator or a",
        "predictor. Use `missing = \"omit\"` to fit the complete rows."), sum(!complete)),
        "latents_missing_data")
    }
    .multilpa_notice(sprintf(
      "%d incomplete rows were left out; %d rows are fitted.", sum(!complete),
      sum(complete)), "latents_rows_dropped")
  }
  kept <- which(complete)
  time <- response$time[kept]
  status <- response$status[kept]
  if (length(kept) < 2L) refuse("Fewer than two complete rows.")
  if (any(!is.finite(time)) || any(time <= 0)) {
    refuse("Every survival time must be positive and finite.")
  }
  if (sum(status) < 1) refuse("No event is observed: every time is censored.")
  discrete <- identical(family, "discrete_survival")
  if (discrete) time <- .survmix_discrete_periods(time, status)
  model_data <- data[kept, , drop = FALSE]
  frame <- .survmix_frame(predictors, model_data, stats::na.fail)
  model_terms <- stats::terms(frame)
  design <- stats::model.matrix(model_terms, frame)
  offset <- stats::model.offset(frame) %||% rep(0, length(kept))
  if (any(!is.finite(design)) || any(!is.finite(offset))) {
    refuse("The evaluated predictors and offsets must be finite.")
  }
  common_columns <- if (is.null(common)) character() else
    .mixture_common_columns(common, model_terms, design)
  has_intercept <- "(Intercept)" %in% colnames(design)
  piecewise <- identical(family, "piecewise_exponential")
  # The baseline (the Cox hazard, the piecewise hazard, or the period logits
  # of a discrete-time model) takes the place of the intercept.
  cox <- family %in% c("cox", "discrete_survival") || piecewise
  if (!cox && !has_intercept) {
    refuse(paste(
      "An accelerated failure time model needs its intercept (the location of",
      "log time); remove `0 +` or `- 1` from `formula`."), "latents_bad_argument")
  }
  x <- if (cox) design[, colnames(design) != "(Intercept)", drop = FALSE] else design
  # The baseline hazard of a Cox model is its intercept: a constant column,
  # or the indicators of every level of a factor (`0 + f`), is aliased with
  # it, so the rank is taken with the constant in the design.
  ranked <- if (cox) cbind(1, x) else x
  if (ncol(x) > 0L && qr(ranked)$rank < ncol(ranked)) {
    refuse(if (cox) paste(
      "The predictors are collinear with each other or with the baseline",
      "hazard, which takes the place of the intercept (a constant predictor,",
      "or `0 +` with a factor): the design is not of full column rank.") else
      "The predictors are collinear: the design is not of full column rank.")
  }
  membership_frame <- .survmix_frame(membership, model_data, stats::na.fail)
  membership_terms <- stats::terms(membership_frame)
  z <- stats::model.matrix(membership_terms, membership_frame)
  z_offset <- stats::model.offset(membership_frame) %||% rep(0, length(kept))
  if (any(!is.finite(z)) || any(!is.finite(z_offset))) {
    refuse("The evaluated membership design and its offset must be finite.")
  }
  if (ncol(z) == 0L || qr(z)$rank < ncol(z)) {
    refuse(paste(
      "The `membership` design is empty or collinear: give `~ 1` or covariates",
      "of full column rank."), "latents_bad_argument")
  }
  membership_design <- list(matrix = z, terms = membership_terms,
                            xlevels = stats::.getXlevels(membership_terms, membership_frame),
                            contrasts = attr(z, "contrasts"))
  intercept_only <- identical(colnames(z), "(Intercept)")
  if (n_classes == 1L && (!intercept_only || any(z_offset != 0))) {
    refuse("`membership` covariates need two or more classes.", "latents_bad_argument")
  }
  if (cox && !piecewise && n_classes > 1L && ncol(x) == 0L && intercept_only && !joint) {
    refuse(paste(
      "A Cox mixture without a predictor or a membership covariate is not",
      "identified: with a non-parametric baseline hazard, any survival curve",
      "is fitted by one class as well as by several. Add predictors, or use a",
      "parametric family."), "latents_not_identified")
  }
  event_times <- if (discrete) seq_len(max(time)) else sort(unique(time[status > 0]))
  log_event_times <- log(time[status > 0])
  spread <- if (length(log_event_times) > 1L) stats::var(log_event_times) else 0
  event_index <- ifelse(status > 0, match(time, event_times), NA_integer_)
  n_baseline <- length(event_times)
  exposure <- NULL
  if (piecewise) {
    intervals <- .survmix_exposure(time, breaks)
    exposure <- intervals$exposure
    event_index <- ifelse(status > 0, intervals$interval, NA_integer_)
    n_baseline <- ncol(exposure)
    # The hazard of an interval is its events over the time at risk in it:
    # without an event it is estimated at zero, the boundary of its log.
    empty <- which(tabulate(event_index, n_baseline) == 0L)
    if (length(empty) > 0L) {
      bounds <- c(0, breaks, Inf)
      refuse(sprintf(paste(
        "No event is observed in %s of the baseline hazard: %s. Its hazard",
        "would be estimated at zero; choose `breaks` with an event in every",
        "interval."), if (length(empty) > 1L) "intervals" else "an interval",
        paste(sprintf("(%s, %s]", format(bounds[empty]), format(bounds[empty + 1L])),
              collapse = ", ")))
    }
  }
  # A discrete-time model: who is at risk in each period, and whose event it
  # is (persons by periods).
  periods <- if (discrete) list(
    at_risk = outer(time, event_times, ">="),
    own = outer(time, event_times, "==") * (status > 0))
  list(family = family,
       type = if (piecewise) "piecewise" else if (discrete) "discrete" else if (cox) "cox" else "aft",
       breaks = breaks, exposure = exposure, n = length(kept),
       n_classes = n_classes, time = time, log_time = log(time), status = status,
       n_events = sum(status), x = x, common = colnames(x) %in% common_columns,
       offset = as.numeric(offset), z = z, z_offset = as.numeric(z_offset),
       scale_shared = scale_shared,
       event_times = event_times, n_event_times = n_baseline,
       event_index = event_index,
       last_index = findInterval(time, event_times),
       at_risk = periods$at_risk, own_event = periods$own,
       # A class whose scale falls under this floor has collapsed on a few
       # coincident times (the likelihood of a location-scale mixture is
       # unbounded there, as a normal mixture's is).
       min_log_scale = 0.5 * log(min_variance * max(spread, .Machine$double.eps)),
       kept_rows = kept, terms = model_terms,
       xlevels = stats::.getXlevels(model_terms, frame),
       contrasts = attr(design, "contrasts"), membership_design = membership_design,
       formula = formula, common_formula = common, membership = membership,
       time_name = response$time_name, event_name = response$event_name)
}

#' The specification in standardized coordinates, with the map back
#'
#' The fit is computed with every predictor column centred at its mean and
#' divided by its standard deviation, the offset centred, and the membership
#' covariates treated the same way (centred only when the membership design
#' has an intercept to absorb the shift). The model is unchanged: the shift
#' of a column moves the intercept (accelerated failure time), or the
#' baseline hazard and the class intercepts (Cox), and its scale divides the
#' coefficient. The optimizer's steps, the stopping rule and the numerical
#' differences of the score then do not depend on the origin or the unit of
#' a predictor (a calendar year, a dose in micrograms).
#' @param spec The specification, in the caller's coordinates.
#' @return `spec` with `x`, `offset` and `z` replaced, and `standardize`: the
#'   `center` and `scale` of the columns of `x` and of `z`, and the offset's
#'   `offset_center`.
#' @noRd
.survmix_standardize <- function(spec) {
  measure <- function(design, centred) {
    constant <- colnames(design) == "(Intercept)"
    center <- if (centred) colMeans(design) else numeric(ncol(design))
    scale <- sqrt(colMeans(sweep(design, 2L, colMeans(design))^2))
    usable <- is.finite(scale) & scale > 0 & !constant
    center[constant] <- 0
    list(center = unname(center), scale = unname(ifelse(usable, scale, 1)))
  }
  x <- measure(spec$x, TRUE)
  z <- measure(spec$z, "(Intercept)" %in% colnames(spec$z))
  offset_center <- mean(spec$offset)
  spec$standardize <- list(x_center = x$center, x_scale = x$scale, z_center = z$center,
                           z_scale = z$scale, offset_center = offset_center)
  spec$x <- sweep(sweep(spec$x, 2L, x$center), 2L, x$scale, `/`)
  spec$z <- sweep(sweep(spec$z, 2L, z$center), 2L, z$scale, `/`)
  spec$offset <- spec$offset - offset_center
  spec
}

#' Parameters in the caller's coordinates from the standardized ones
#'
#' The exact inverse of the reparametrization of `.survmix_standardize()`. It
#' is affine in the packed vector (the baseline jumps are on the log scale).
#' @param working The standardized specification.
#' @param params Parameters in standardized coordinates.
#' @return Parameters in the caller's coordinates.
#' @noRd
.survmix_raw_params <- function(working, params) {
  by <- working$standardize
  k <- working$n_classes
  constant <- colnames(working$x) == "(Intercept)"
  beta <- params$beta / by$x_scale
  shift <- as.vector(crossprod(by$x_center, beta))
  if (identical(working$type, "aft")) {
    beta[constant, ] <- beta[constant, ] - shift - by$offset_center
  } else {
    # eta_k = alpha_k + x'beta_k + offset: class 1's shift goes to the baseline.
    params$alpha <- params$alpha - (shift - shift[[1L]])
    params$log_hazard <- params$log_hazard - shift[[1L]] - by$offset_center
  }
  params$beta <- beta
  gamma <- sweep(params$gamma, 2L, by$z_scale, `/`)
  intercept <- colnames(working$z) == "(Intercept)"
  gamma[, intercept] <- gamma[, intercept] - as.vector(gamma %*% by$z_center)
  params$gamma <- gamma
  params
}

#' Parameters in standardized coordinates from the caller's
#'
#' The inverse of `.survmix_raw_params()`.
#' @param working The standardized specification.
#' @param params Parameters in the caller's coordinates.
#' @return Parameters in standardized coordinates.
#' @noRd
.survmix_working_params <- function(working, params) {
  by <- working$standardize
  constant <- colnames(working$x) == "(Intercept)"
  shift <- as.vector(crossprod(by$x_center, params$beta))
  beta <- params$beta * by$x_scale
  if (identical(working$type, "aft")) {
    beta[constant, ] <- beta[constant, ] + shift + by$offset_center
  } else {
    params$alpha <- params$alpha + (shift - shift[[1L]])
    params$log_hazard <- params$log_hazard + shift[[1L]] + by$offset_center
  }
  params$beta <- beta
  gamma <- params$gamma
  intercept <- colnames(working$z) == "(Intercept)"
  gamma[, intercept] <- gamma[, intercept] + as.vector(gamma %*% by$z_center)
  params$gamma <- sweep(gamma, 2L, by$z_scale, `*`)
  params
}

#' A fit's survival estimates as a start of the same model on other rows
#'
#' The fit's estimates are carried to the standardized coordinates of the
#' replicate. The jumps of a Cox baseline belong to the event times of the
#' data, which a resample or a new draw does not share: they are profiled
#' out at the fit's coefficients, first with the prior class probabilities
#' as weights and then with the posteriors those jumps give.
#' @param spec The replicate's standardized survival specification.
#' @param layout Its layout (`.survmix_layout()`).
#' @param fit_spec,fit_layout,params The fit's survival specification,
#'   layout and estimates, in the caller's coordinates.
#' @param posterior_at A function of the survival parameters returning the
#'   posterior class probabilities of the rows.
#' @return Parameters in standardized coordinates. An error when the model
#'   is not the fit's or a value is not finite.
#' @noRd
.survmix_estimates_start <- function(spec, layout, fit_spec, fit_layout, params,
                                     posterior_at) {
  structural <- function(layout) layout$names[seq_len(layout$n_structural)]
  stopifnot(identical(spec$family, fit_spec$family), identical(spec$type, fit_spec$type),
            identical(spec$breaks, fit_spec$breaks),
            identical(structural(layout), structural(fit_layout)))
  cox <- identical(spec$type, "cox")
  if (cox) params$log_hazard <- matrix(0, spec$n_event_times, spec$n_classes)
  params <- .survmix_working_params(spec, params)
  if (cox) {
    params <- .survmix_profile_baseline(spec, params, exp(.survmix_log_prior(spec, params)))
    params <- .survmix_profile_baseline(spec, params, posterior_at(params))
  }
  stopifnot(all(is.finite(.survmix_pack(layout, params))))
  params
}

#' A survival mixture's replicate start: EM from the full-sample estimates
#' @param spec The replicate's standardized specification.
#' @param layout Its layout.
#' @param max_iter,tol The EM controls of the screening run.
#' @return The screened EM run from the estimates, or `NULL`: outside a
#'   replicate's fit, for a model that is not the fit's, and where the run
#'   from the estimates degenerates; the replicate then has the starts of
#'   the fit.
#' @noRd
.survmix_replicate_start <- function(spec, layout, max_iter, tol) {
  fit <- .latents_replicate_warm("latents_survival_mixture")
  if (is.null(fit) || is.null(fit$params)) return(NULL)
  run <- tryCatch({
    params <- .survmix_estimates_start(
      spec, layout, fit$spec, fit$layout, fit$params,
      function(params) .survmix_evaluate(spec, layout, params)$posterior)
    .survmix_em(spec, layout, params, max_iter, tol)
  }, error = \(condition) NULL)
  if (is.null(run) || run$degenerate || !is.finite(run$log_likelihood)) return(NULL)
  .latents_replicate_taken()
  run
}

#' The matrix of the affine map from standardized to raw packed parameters
#' @return A square matrix `B`: raw = `B %*% standardized + constant`.
#' @noRd
.survmix_raw_map <- function(working, layout) {
  to_raw <- function(theta) {
    .survmix_pack(layout, .survmix_raw_params(working, .survmix_unpack(layout, theta)))
  }
  origin <- to_raw(numeric(length(layout$names)))
  map <- vapply(seq_along(layout$names), function(j) {
    unit <- numeric(length(layout$names))
    unit[[j]] <- 1
    to_raw(unit) - origin
  }, numeric(length(layout$names)))
  matrix(map, length(layout$names), dimnames = list(layout$names, layout$names))
}

#' Where each parameter of a survival mixture sits in the packed vector
#'
#' The packed vector holds, in order, the regression coefficients of each
#' class (a `common` coefficient once, after the classes), the log scales
#' (AFT other than exponential), the class intercepts against class 1 (Cox),
#' the membership logits, and last the log baseline jumps (Cox) or the log
#' baseline hazards of the intervals (piecewise exponential). `long` lists
#' the position of every class-by-parameter entry,
#' so a derivative computed per class is summed into the packed order.
#' @param spec The specification.
#' @return A list: `names`, the index matrices `beta` (terms by classes),
#'   `scale`, `alpha`, `gamma` and `hazard` (zero where a parameter is fixed),
#'   `long`, `n_structural` (all but the baseline jumps of a Cox model) and `regression`
#'   (the positions the regression M-step moves).
#' @noRd
.survmix_layout <- function(spec) {
  k <- spec$n_classes
  classes <- paste0("class_", seq_len(k))
  terms <- colnames(spec$x)
  p <- length(terms)
  shared <- which(spec$common)
  own <- which(!spec$common)
  # Every pairing of two sets of labels, the first varying fastest; none
  # when either set is empty (paste0() would return one label).
  cross <- function(first, second, label) {
    if (length(first) == 0L || length(second) == 0L) return(character())
    as.vector(outer(first, second, label))
  }
  names <- c(cross(terms[own], classes, function(term, class) paste0(class, ":", term)),
             if (length(shared) > 0L) paste0("common:", terms[shared]))
  beta <- matrix(0L, p, k)
  beta[own, ] <- seq_len(length(own) * k)
  beta[shared, ] <- length(own) * k + seq_along(shared)
  count <- length(names)
  scale <- integer(k)
  if (identical(spec$type, "aft") && !identical(spec$family, "exponential")) {
    scale <- if (spec$scale_shared) rep(count + 1L, k) else count + seq_len(k)
    names <- c(names, if (spec$scale_shared) "log_scale" else
      paste0(classes, ":log_scale"))
    count <- length(names)
  }
  alpha <- integer(k)
  if (!identical(spec$type, "aft") && k > 1L) {
    alpha[-1L] <- count + seq_len(k - 1L)
    names <- c(names, paste0(classes[-1L], ":(Intercept)"))  # k > 1 here
    count <- length(names)
  }
  q <- ncol(spec$z)
  gamma <- matrix(count + seq_len((k - 1L) * q), k - 1L, q)
  names <- c(names, cross(classes[-1L], colnames(spec$z), function(class, term) {
    paste0("membership:", class, ":", term)
  }))
  n_structural <- length(names)
  hazard <- matrix(0L, 0L, k)
  if (identical(spec$type, "cox")) {
    j <- spec$n_event_times
    # One jump per event time, shared by the classes.
    hazard <- matrix(n_structural + seq_len(j), j, k)
    names <- c(names, paste0("baseline:", seq_len(j)))
  }
  if (identical(spec$type, "piecewise")) {
    # One log hazard per interval, shared by the classes; they are few and
    # belong to the model's parameters, unlike the jumps of a Cox baseline.
    j <- spec$n_event_times
    hazard <- matrix(n_structural + seq_len(j), j, k)
    names <- c(names, paste0("log_baseline:", seq_len(j)))
    n_structural <- length(names)
  }
  moved <- c(beta, scale, alpha)
  if (identical(spec$type, "discrete")) {
    # One logit per period, shared by the classes: parameters of the model
    # as any other (counted, and moved by the regression M-step).
    j <- spec$n_event_times
    hazard <- matrix(n_structural + seq_len(j), j, k)
    names <- c(names, paste0("period:", seq_len(j)))
    n_structural <- length(names)
    moved <- c(moved, hazard)
  }
  list(names = names, beta = beta, scale = scale, alpha = alpha, gamma = gamma,
       hazard = hazard, n_structural = n_structural,
       regression = sort(unique(moved[moved > 0L])),
       long = c(as.vector(beta), scale, alpha[-1L], as.vector(gamma), as.vector(hazard)))
}

#' Packed vector to parameters
#' @param layout `.survmix_layout()`.
#' @param theta The packed vector.
#' @return A list: `beta` (terms by classes), `log_scale`, `alpha`, `gamma`
#'   (classes by membership terms, first row zero) and `log_hazard` (event
#'   times by classes).
#' @noRd
.survmix_unpack <- function(layout, theta) {
  read <- function(index) {
    out <- numeric(length(index))
    out[index > 0L] <- theta[index[index > 0L]]
    out
  }
  k <- ncol(layout$beta)
  list(beta = matrix(read(layout$beta), nrow(layout$beta), k),
       log_scale = read(layout$scale), alpha = read(layout$alpha),
       gamma = rbind(0, matrix(read(layout$gamma), k - 1L, ncol(layout$gamma))),
       log_hazard = matrix(read(layout$hazard), nrow(layout$hazard), k))
}

#' Parameters to the packed vector
#' @noRd
.survmix_pack <- function(layout, params) {
  theta <- numeric(length(layout$names))
  place <- function(theta, index, values) {
    theta[index[index > 0L]] <- values[index > 0L]
    theta
  }
  theta <- place(theta, as.vector(layout$beta), as.vector(params$beta))
  theta <- place(theta, layout$scale, params$log_scale)
  theta <- place(theta, layout$alpha, params$alpha)
  theta <- place(theta, as.vector(layout$gamma),
                 as.vector(params$gamma[-1L, , drop = FALSE]))
  theta <- place(theta, as.vector(layout$hazard), as.vector(params$log_hazard))
  stats::setNames(theta, layout$names)
}

#' Sums over the risk sets of the event times
#'
#' Row `j` is the sum of `values` over the rows still at risk at the `j`-th
#' event time, those whose time is not before it.
#' @param values A rows-by-classes matrix.
#' @param last_index Per row, how many event times are at or before its time.
#' @param n_times Number of event times.
#' @return An event-times-by-classes matrix.
#' @noRd
.survmix_risk_sums <- function(values, last_index, n_times) {
  totals <- matrix(0, n_times + 1L, ncol(values))
  sums <- rowsum(values, last_index + 1L)
  totals[as.integer(rownames(sums)), ] <- sums
  backwards <- rev(seq_len(n_times + 1L))
  cumulated <- matrix(apply(totals[backwards, , drop = FALSE], 2L, cumsum), n_times + 1L)
  cumulated[backwards, , drop = FALSE][-1L, , drop = FALSE]
}

#' Sums over the events at each event time
#' @param values A rows-by-classes matrix.
#' @param event_index Per row, the index of its event time (`NA` if censored).
#' @param n_times Number of event times.
#' @return An event-times-by-classes matrix.
#' @noRd
.survmix_event_sums <- function(values, event_index, n_times) {
  totals <- matrix(0, n_times, ncol(values))
  events <- !is.na(event_index)
  sums <- rowsum(values[events, , drop = FALSE], event_index[events])
  totals[as.integer(rownames(sums)), ] <- sums
  totals
}

#' Inverse Mills ratio of the upper tail: `dnorm(z) / pnorm(z, lower = FALSE)`
#'
#' Formed in log space; beyond 100 the two logs agree to all their digits
#' (both are about `-z^2 / 2`) and their difference has none left, so the
#' asymptotic series `z + 1/z - 2/z^3 + 10/z^5 - 74/z^7` is used there (its
#' next term is under 1e-15 of `z`).
#' @param z A numeric vector or matrix.
#' @return The ratio, of the shape of `z`.
#' @noRd
.survmix_inverse_mills <- function(z) {
  far <- z > 100
  near <- ifelse(far, 0, z)
  series <- z + 1 / z - 2 / z^3 + 10 / z^5 - 74 / z^7
  ifelse(far, series,
         exp(stats::dnorm(near, log = TRUE) -
               stats::pnorm(near, lower.tail = FALSE, log.p = TRUE)))
}

#' A weight times a derivative, zero where the weight is zero
#'
#' A class with posterior zero for a row has a log density of minus infinity
#' there and a derivative that overflowed; the row's score does not involve
#' that class, and `0 * Inf` would make it `NaN`.
#' @param weights,values Numeric arrays of one shape, or a weight per row of
#'   a matrix of values.
#' @return Their product, exactly zero where `weights` is.
#' @noRd
.survmix_weighted <- function(weights, values) {
  product <- weights * values
  # `weights` is of the shape of `values`, or one weight per row of it.
  product[rep_len(!(weights > 0), length(product))] <- 0
  product
}

#' Log density and log survival function of the standardized log time
#'
#' @param family An accelerated failure time family.
#' @param standardized `(log t - eta) / sigma`, rows by classes.
#' @param status The event indicator per row.
#' @return A list: `log_density` (the event's log density of the error, or
#'   the censored time's log survival function) and `slope`, its derivative
#'   in the standardized value.
#' @noRd
.survmix_error <- function(family, standardized, status) {
  if (family %in% c("exponential", "weibull")) {
    # Extreme value (minimum): log f = z - exp(z), log S = -exp(z).
    risk <- exp(standardized)
    return(list(log_density = status * standardized - risk, slope = status - risk))
  }
  if (identical(family, "lognormal")) {
    log_survival <- stats::pnorm(standardized, lower.tail = FALSE, log.p = TRUE)
    log_density <- stats::dnorm(standardized, log = TRUE)
    return(list(log_density = status * log_density + (1 - status) * log_survival,
                slope = -status * standardized -
                  (1 - status) * .survmix_inverse_mills(standardized)))
  }
  # Logistic: log f = log p + log(1 - p), log S = log(1 - p), p = plogis(z).
  log_p <- stats::plogis(standardized, log.p = TRUE)
  log_survival <- stats::plogis(-standardized, log.p = TRUE)
  p <- exp(log_p)
  list(log_density = status * (log_p + log_survival) + (1 - status) * log_survival,
       slope = status * (1 - 2 * p) - (1 - status) * p)
}

#' Class log densities of every row, with their derivatives
#'
#' @param spec The specification.
#' @param params The parameters.
#' @return A list: `log_density` (rows by classes), `d_eta` (its derivative
#'   in the linear predictor), `d_log_scale` (AFT), and for the Cox model
#'   `relative` (`exp(eta)`) and `hazard` (the baseline jumps).
#' @noRd
.survmix_pieces <- function(spec, params) {
  n <- spec$n
  k <- spec$n_classes
  eta <- spec$x %*% params$beta + spec$offset +
    matrix(params$alpha, n, k, byrow = TRUE)
  if (identical(spec$type, "aft")) {
    scale <- matrix(exp(params$log_scale), n, k, byrow = TRUE)
    standardized <- (spec$log_time - eta) / scale
    error <- .survmix_error(spec$family, standardized, spec$status)
    return(list(
      log_density = error$log_density - spec$status * (log(scale) + spec$log_time),
      d_eta = -error$slope / scale,
      d_log_scale = -error$slope * standardized - spec$status))
  }
  if (identical(spec$type, "discrete")) return(.survmix_discrete_pieces(spec, params, eta))
  hazard <- exp(params$log_hazard)
  cumulative <- .survmix_cumulative_baseline(spec, hazard)
  relative <- exp(eta)
  jump <- params$log_hazard[ifelse(is.na(spec$event_index), 1L, spec$event_index), ,
                            drop = FALSE]
  list(log_density = spec$status * (jump + eta) - cumulative * relative,
       d_eta = spec$status - cumulative * relative, relative = relative, hazard = hazard)
}

#' The periods of a discrete-time survival outcome
#'
#' @param period The time of every row: the number of the period (1, 2, ...)
#'   in which the event or the censoring happened.
#' @param status The event indicator of every row.
#' @return `period` as integers; `latents_bad_data` when it is not a whole
#'   number from 1, or a period has no event (its hazard is not estimable).
#' @noRd
.survmix_discrete_periods <- function(period, status) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  whole <- all(is.finite(period)) && all(period >= 1) &&
    all(abs(period - round(period)) < sqrt(.Machine$double.eps))
  if (!whole) {
    refuse(paste(
      "A discrete-time survival model needs the time as the number of the",
      "period (1, 2, ...) in which the event or the censoring happened."))
  }
  # Every period needs an event, so there cannot be more periods than events
  # (asked before the periods are counted out).
  if (max(period) > max(sum(status), 1)) {
    refuse(sprintf(paste(
      "The largest period is %s but only %d events are observed: the periods",
      "must count from 1, with an event observed in each."),
      format(max(period), scientific = FALSE), as.integer(sum(status))))
  }
  period <- as.integer(round(period))
  events <- tabulate(period[status > 0], max(period))
  if (any(events == 0L)) {
    refuse(sprintf(paste(
      "No event is observed in period %s, so its hazard is not estimable;",
      "merge periods or end the observation window earlier."),
      paste(which(events == 0L), collapse = ", ")))
  }
  period
}

#' Class log densities of a discrete-time survival outcome
#'
#' The hazard of period `j` in class `k` is `plogis(tau_j + eta_k)`: period
#' logits shared by the classes and the class's linear predictor
#' (proportional odds; Muthen & Masyn, 2005). A person at risk for the periods
#' 1 to `t` contributes `1 - h` for each period survived and `h` for the
#' period of the event.
#' @param spec The specification (`at_risk`, `own_event`: persons by periods).
#' @param params The parameters; `log_hazard` holds the period logits.
#' @param eta Persons by classes: the linear predictor.
#' @return A list: `log_density`, `d_eta` (persons by classes) and
#'   `period_hazard`, per class the persons-by-periods hazards, zero where the
#'   person is no longer at risk.
#' @noRd
.survmix_discrete_pieces <- function(spec, params, eta) {
  k <- spec$n_classes
  per_class <- lapply(seq_len(k), function(class) {
    logit <- outer(eta[, class], params$log_hazard[, class], "+")
    list(log_survival = rowSums(spec$at_risk * stats::plogis(-logit, log.p = TRUE)),
         hazard = spec$at_risk * stats::plogis(logit))
  })
  log_survival <- vapply(per_class, `[[`, numeric(spec$n), "log_survival")
  expected <- vapply(per_class, function(one) rowSums(one$hazard), numeric(spec$n))
  jump <- params$log_hazard[ifelse(is.na(spec$event_index), 1L, spec$event_index), ,
                            drop = FALSE]
  # An event in period t: h_t prod_{j < t} (1 - h_j) = exp(logit_t) prod_{j <= t} (1 - h_j).
  list(log_density = spec$status * (jump + eta) + matrix(log_survival, spec$n, k),
       d_eta = spec$status - matrix(expected, spec$n, k),
       period_hazard = lapply(per_class, `[[`, "hazard"))
}

#' Gradient of a weighted sum of class log densities, in packed order
#'
#' With the posteriors as weights and the priors given, the gradient of the
#' log likelihood; with any other weights and no prior, the gradient of the
#' expected complete-data log likelihood in the regression parameters.
#' @param weights Rows by classes.
#' @param prior Rows by classes, or `NULL` to leave the membership logits out.
#' @return The gradient, one entry per packed parameter.
#' @noRd
.survmix_gradient <- function(spec, layout, pieces, weights, prior = NULL) {
  k <- spec$n_classes
  weighted <- .survmix_weighted(weights, pieces$d_eta)
  long <- c(
    as.vector(crossprod(spec$x, weighted)),
    if (identical(spec$type, "aft")) {
      colSums(.survmix_weighted(weights, pieces$d_log_scale))
    } else {
      numeric(k)
    },
    colSums(weighted)[-1L],
    if (is.null(prior)) numeric(length(layout$gamma)) else
      as.vector(t(crossprod(spec$z, (weights - prior)[, -1L, drop = FALSE]))),
    if (.survmix_has_baseline(spec)) {
      as.vector(.survmix_event_sums(weights, spec$event_index, spec$n_event_times) -
                  pieces$hazard * .survmix_risk_totals(
                    spec, .survmix_weighted(weights, pieces$relative)))
    } else if (identical(spec$type, "discrete")) {
      unlist(lapply(seq_len(k), function(class) {
        colSums(.survmix_weighted(weights[, class],
                                  spec$own_event - pieces$period_hazard[[class]]))
      }))
    })
  out <- numeric(length(layout$names))
  free <- layout$long > 0L
  sums <- rowsum(long[free], layout$long[free])
  out[as.integer(rownames(sums))] <- sums
  out
}

#' Per-row scores of the log likelihood, in packed order
#' @param posterior,prior Rows by classes.
#' @return Rows by packed parameters.
#' @noRd
.survmix_scores <- function(spec, layout, pieces, posterior, prior) {
  k <- spec$n_classes
  weighted <- .survmix_weighted(posterior, pieces$d_eta)
  per_class <- function(block) do.call(cbind, lapply(seq_len(k), block))
  long <- cbind(
    per_class(function(class) spec$x * weighted[, class]),
    if (identical(spec$type, "aft")) {
      .survmix_weighted(posterior, pieces$d_log_scale)
    } else {
      matrix(0, spec$n, k)
    },
    weighted[, -1L, drop = FALSE],
    # Membership logits: term by term, each over the classes after the first.
    do.call(cbind, lapply(seq_len(ncol(spec$z)), function(term) {
      (posterior - prior)[, -1L, drop = FALSE] * spec$z[, term]
    })),
    if (.survmix_has_baseline(spec)) {
      times <- seq_len(spec$n_event_times)
      at_risk <- spec$exposure %||% outer(spec$last_index, times, ">=")
      own <- outer(spec$event_index, times, function(index, time) {
        !is.na(index) & index == time
      })
      per_class(function(class) {
        .survmix_weighted(posterior[, class], own - at_risk * tcrossprod(
          pieces$relative[, class], pieces$hazard[, class]))
      })
    } else if (identical(spec$type, "discrete")) {
      per_class(function(class) {
        .survmix_weighted(posterior[, class],
                          spec$own_event - pieces$period_hazard[[class]])
      })
    })
  free <- layout$long > 0L
  sums <- rowsum(t(long[, free, drop = FALSE]), layout$long[free])
  out <- matrix(0, spec$n, length(layout$names))
  out[, as.integer(rownames(sums))] <- t(sums)
  out
}

#' Log prior class probabilities of every row
#' @return Rows by classes.
#' @noRd
.survmix_log_prior <- function(spec, params) {
  logits <- tcrossprod(spec$z, params$gamma)
  # The offset of `membership` belongs to the logit of every class against
  # the first, whose own logit is zero.
  if (!is.null(spec$z_offset)) logits[, -1L] <- logits[, -1L] + spec$z_offset
  top <- apply(logits, 1L, max)
  logits - (top + log(rowSums(exp(logits - top))))
}

#' Log likelihood of a survival mixture, with posteriors and derivatives
#'
#' @param derivatives `"none"`, `"gradient"` (of the log likelihood, packed
#'   order) or `"scores"` (per row).
#' @return A list: `log_likelihood` (per row), `posterior`, `prior`, and the
#'   requested `gradient` or `scores`.
#' @noRd
.survmix_evaluate <- function(spec, layout, params,
                              derivatives = c("none", "gradient", "scores")) {
  derivatives <- match.arg(derivatives)
  pieces <- .survmix_pieces(spec, params)
  log_prior <- .survmix_log_prior(spec, params)
  joint <- log_prior + pieces$log_density
  top <- apply(joint, 1L, max)
  log_likelihood <- top + log(rowSums(exp(joint - top)))
  posterior <- exp(joint - log_likelihood)
  out <- list(log_likelihood = log_likelihood, posterior = posterior,
              prior = exp(log_prior))
  if (identical(derivatives, "gradient")) {
    out$gradient <- .survmix_gradient(spec, layout, pieces, posterior, out$prior)
  }
  if (identical(derivatives, "scores")) {
    out$scores <- .survmix_scores(spec, layout, pieces, posterior, out$prior)
  }
  out
}

#' The baseline jumps that maximize the weighted Cox likelihood
#'
#' Given the coefficients, the Breslow estimator with the class weights: the
#' number of events at a time over the weighted relative hazards of those at
#' risk, summed over the classes.
#' @param weights Rows by classes.
#' @return `params` with `log_hazard` replaced.
#' @noRd
.survmix_profile_baseline <- function(spec, params, weights) {
  eta <- spec$x %*% params$beta + spec$offset +
    matrix(params$alpha, spec$n, spec$n_classes, byrow = TRUE)
  events <- rowSums(.survmix_event_sums(weights, spec$event_index, spec$n_event_times))
  at_risk <- rowSums(.survmix_risk_totals(spec, .survmix_weighted(weights, exp(eta))))
  params$log_hazard <- matrix(log(events / at_risk), length(events), spec$n_classes)
  params
}

#' Membership logits that maximize the weighted multinomial likelihood
#' @param gamma The current logits (classes by terms), the starting point.
#' @param weights Rows by classes.
#' @return The updated logits.
#' @noRd
.survmix_membership_step <- function(spec, gamma, weights) {
  k <- spec$n_classes
  if (k == 1L) return(gamma)
  q <- ncol(spec$z)
  # The class shares are the maximum only when the design is an intercept
  # alone: any other single column (`~ 0 + z`) is a slope, and an offset
  # moves the intercept's maximum too.
  shares <- identical(colnames(spec$z), "(Intercept)") &&
    all((spec$z_offset %||% 0) == 0) && all(spec$z == 1)
  if (shares) {
    share <- colSums(weights) / sum(weights)
    return(matrix(log(share) - log(share[[1L]]), k, 1L))
  }
  read <- function(free) rbind(0, matrix(free, k - 1L, q))
  state <- new.env(parent = emptyenv())
  evaluate <- function(free) {
    if (!identical(state$at, free)) {
      params <- list(gamma = read(free))
      log_prior <- .survmix_log_prior(spec, params)
      state$at <- free
      state$value <- -sum(.survmix_weighted(weights, log_prior)) / spec$n
      state$gradient <- -as.vector(t(crossprod(
        spec$z, (weights - exp(log_prior))[, -1L, drop = FALSE]))) / spec$n
    }
    state
  }
  fitted <- stats::optim(as.vector(gamma[-1L, , drop = FALSE]),
                         function(free) evaluate(free)$value,
                         function(free) evaluate(free)$gradient, method = "BFGS",
                         control = list(maxit = 100L, reltol = 1e-13))
  read(fitted$par)
}

#' One M-step: membership logits, regression parameters and baseline
#'
#' The regression parameters maximize the expected complete-data log
#' likelihood by a quasi-Newton search from their current values (a bounded
#' number of steps, each of which increases it, so EM stays monotone); for the
#' Cox model the baseline is profiled out at every point, which makes that
#' objective the weighted partial likelihood.
#' @param weights Rows by classes: the posteriors.
#' @param steps Bound on the quasi-Newton iterations.
#' @return The updated parameters.
#' @noRd
.survmix_m_step <- function(spec, layout, params, weights, steps = 30L) {
  params$gamma <- .survmix_membership_step(spec, params$gamma, weights)
  cox <- .survmix_has_baseline(spec)
  free <- layout$regression
  theta <- .survmix_pack(layout, params)
  at <- function(values) {
    theta[free] <- values
    moved <- .survmix_unpack(layout, theta)
    if (cox) .survmix_profile_baseline(spec, moved, weights) else moved
  }
  if (length(free) == 0L) return(at(numeric()))
  state <- new.env(parent = emptyenv())
  evaluate <- function(values) {
    if (!identical(state$at, values)) {
      moved <- at(values)
      pieces <- .survmix_pieces(spec, moved)
      state$at <- values
      state$value <- -sum(.survmix_weighted(weights, pieces$log_density)) / spec$n
      state$gradient <- -.survmix_gradient(spec, layout, pieces, weights)[free] / spec$n
    }
    state
  }
  fitted <- stats::optim(theta[free], function(values) evaluate(values)$value,
                         function(values) evaluate(values)$gradient, method = "BFGS",
                         control = list(maxit = steps, reltol = 1e-13))
  at(fitted$par)
}

#' Starting parameters: one regression for everyone
#' @return Parameters with every class at the one-class estimates.
#' @noRd
.survmix_initial <- function(spec, layout) {
  params <- .survmix_unpack(layout, numeric(length(layout$names)))
  if (identical(spec$type, "aft")) {
    params$beta[colnames(spec$x) == "(Intercept)", ] <- mean(spec$log_time)
    if (!identical(spec$family, "exponential")) {
      params$log_scale[] <- log(max(stats::sd(spec$log_time), 1e-3))
    }
  }
  if (identical(spec$type, "discrete")) {
    # The observed hazard of each period (an event is observed in each).
    observed <- colSums(spec$own_event) / colSums(spec$at_risk)
    params$log_hazard[] <- stats::qlogis(pmin(pmax(observed, 1e-6), 1 - 1e-6))
  }
  weights <- matrix(1 / spec$n_classes, spec$n, spec$n_classes)
  .survmix_m_step(spec, layout, params, weights, steps = 200L)
}

#' Residuals of the one-regression start, to split the rows on
#'
#' The standardized log time (AFT) or the martingale residual (Cox): rows
#' that fail early for their predictors at one end, late or censored ones at
#' the other.
#' @noRd
.survmix_residuals <- function(spec, params) {
  eta <- as.vector(spec$x %*% params$beta[, 1L]) + spec$offset
  if (identical(spec$type, "aft")) {
    return((spec$log_time - eta) / exp(params$log_scale[[1L]]))
  }
  if (identical(spec$type, "discrete")) {
    # Expected events over the periods at risk, less the observed one.
    hazard <- stats::plogis(outer(eta, params$log_hazard[, 1L], "+"))
    return(rowSums(spec$at_risk * hazard) - spec$status)
  }
  cumulative <- .survmix_cumulative_baseline(spec, exp(params$log_hazard[, 1L, drop = FALSE]))
  as.vector(cumulative) * exp(eta) - spec$status
}

#' Starting class weights of one start
#'
#' @param kind `"residuals"` (classes are quantile groups of the residuals),
#'   `"noisy"` (the same after adding noise to them) or `"random"` (a random
#'   partition).
#' @return Rows by classes; each row 0.9 on its class.
#' @noRd
.survmix_start_weights <- function(spec, residuals, kind) {
  k <- spec$n_classes
  if (k == 1L) return(matrix(1, spec$n, 1L))
  class <- if (identical(kind, "random")) {
    sample(rep_len(seq_len(k), spec$n))
  } else {
    noise <- if (identical(kind, "noisy")) {
      stats::rnorm(spec$n, sd = stats::runif(1L, 0.3, 1.5) * stats::sd(residuals))
    } else {
      0
    }
    ranked <- rank(residuals + noise, ties.method = "first")
    sample(k)[pmin(k, 1L + floor(k * (ranked - 1) / spec$n))]
  }
  weights <- matrix(0.1 / (k - 1L), spec$n, k)
  weights[cbind(seq_len(spec$n), class)] <- 0.9
  weights
}

#' Whether a point is degenerate
#'
#' The likelihood is not finite, a class has emptied, or the scale of a class
#' has collapsed under the floor (an accelerated failure time model other
#' than the exponential). Asked after every EM iteration and again of the
#' point the quasi-Newton finish returns.
#' @param evaluation `.survmix_evaluate()` at `params`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.survmix_degenerate <- function(spec, params, evaluation) {
  !is.finite(sum(evaluation$log_likelihood)) ||
    min(colMeans(evaluation$posterior)) < 1e-6 ||
    (identical(spec$type, "aft") && !identical(spec$family, "exponential") &&
       min(params$log_scale) < spec$min_log_scale)
}

#' Run EM from given parameters
#'
#' Stops when the log likelihood per row changes by less than `tol`, at
#' `max_iter`, or when the start degenerates (`.survmix_degenerate()`).
#' @return A list: `params`, `log_likelihood`, `iterations`, `em_converged`
#'   (the stopping rule of EM was met), `degenerate`.
#' @noRd
.survmix_em <- function(spec, layout, params, max_iter, tol, iterations = 0L) {
  previous <- -Inf
  em_converged <- FALSE
  current <- .survmix_evaluate(spec, layout, params)
  total <- sum(current$log_likelihood)
  degenerate <- .survmix_degenerate(spec, params, current)
  # EM is sequential: each iteration starts from the previous one's estimate.
  while (iterations < max_iter && !degenerate) {
    params <- .survmix_m_step(spec, layout, params, current$posterior)
    iterations <- iterations + 1L
    current <- .survmix_evaluate(spec, layout, params)
    previous <- total
    total <- sum(current$log_likelihood)
    degenerate <- .survmix_degenerate(spec, params, current)
    if (!degenerate && abs(total - previous) < tol * spec$n) {
      em_converged <- TRUE
      break
    }
  }
  list(params = params, log_likelihood = total, iterations = iterations,
       em_converged = em_converged, degenerate = degenerate)
}

#' The largest score per row that counts as a stationary point
#'
#' The fit is stationary when no coordinate of the score of the log
#' likelihood, in standardized coordinates and divided by the number of rows,
#' exceeds this. In those coordinates a predictor has unit spread, so the
#' rule does not move with its origin or unit.
#' @noRd
.survmix_score_tolerance <- 1e-5

#' Quasi-Newton finish on the log likelihood itself
#'
#' EM approaches the maximum linearly; from where it stops, a quasi-Newton
#' search on the log likelihood with its exact gradient brings the score to
#' zero. A pass that stops with the score above `.survmix_score_tolerance`
#' is restarted from its end point (a fresh curvature estimate), at most
#' twice. A pass is kept only if the log likelihood did not decrease and the
#' point it reached is not degenerate: the likelihood of a location-scale
#' mixture is unbounded where a scale collapses, and a search that set out
#' for that point is discarded, the start keeping its EM estimate.
#' @return The EM result with `params` and `log_likelihood` updated, and
#'   `converged`: the last pass kept ended by its own stopping rule (or, when
#'   none was kept, EM did) and the score at the returned point is within the
#'   tolerance; `score`, that score per row.
#' @noRd
.survmix_finish <- function(spec, layout, result, passes = 3L) {
  result$converged <- FALSE
  result$stopped <- FALSE
  result$score <- NA_real_
  if (result$degenerate) return(result)
  state <- new.env(parent = emptyenv())
  evaluate <- function(theta) {
    if (!identical(state$at, theta)) {
      at <- .survmix_evaluate(spec, layout, .survmix_unpack(layout, theta), "gradient")
      state$at <- theta
      state$value <- -sum(at$log_likelihood) / spec$n
      state$gradient <- -at$gradient / spec$n
    }
    state
  }
  score_at <- function(params) {
    gradient <- .survmix_evaluate(spec, layout, params, "gradient")$gradient
    if (all(is.finite(gradient))) max(abs(gradient), 0) / spec$n else Inf
  }
  stopped <- result$em_converged
  pass <- 0L
  # Sequential: each pass starts where the last one ended.
  while (pass < passes && result$iterations > 0L) {
    pass <- pass + 1L
    fitted <- stats::optim(.survmix_pack(layout, result$params),
                           function(theta) evaluate(theta)$value,
                           function(theta) evaluate(theta)$gradient, method = "BFGS",
                           control = list(maxit = 500L, reltol = 1e-15))
    value <- -fitted$value * spec$n
    params <- .survmix_unpack(layout, fitted$par)
    kept <- is.finite(value) && value >= result$log_likelihood &&
      !.survmix_degenerate(spec, params, .survmix_evaluate(spec, layout, params))
    if (!kept) break
    result$params <- params
    result$log_likelihood <- value
    stopped <- fitted$convergence == 0L
    if (stopped && score_at(params) <= .survmix_score_tolerance) break
  }
  result$score <- score_at(result$params)
  result$stopped <- stopped
  result$converged <- stopped && result$score <= .survmix_score_tolerance
  result
}

#' Which screened starts are run to convergence
#'
#' The three best by log likelihood. Under `select_start = "converged"` a
#' start whose EM already met its stopping rule while screened comes before
#' one that did not, so that the preference is applied before the field is
#' cut to three, not after.
#' @param value Log likelihood per start, `-Inf` for a degenerate one.
#' @param em_converged Whether each start's EM stopped by its rule.
#' @param select_start `"likelihood"` or `"converged"`.
#' @return The indices of the finalists, best first (none when no start has
#'   a finite likelihood).
#' @noRd
.survmix_finalists <- function(value, em_converged, select_start, n_finalists = 3L) {
  prefer <- identical(select_start, "converged") & em_converged
  ranked <- order(!prefer, -value, seq_along(value))
  ranked <- ranked[is.finite(value[ranked])]
  utils::head(ranked, n_finalists)
}

#' Which starts reached the selected start's likelihood
#'
#' Two-sided: a completed start above the selected one (which
#' `select_start = "converged"` allows) is another solution, not a replicate.
#' @param value Log likelihood per start.
#' @param selected The selected start.
#' @param completed Whether each start was run to convergence.
#' @param n Number of rows, for the package's replication tolerance.
#' @return A logical vector, one entry per start.
#' @noRd
.survmix_replicated <- function(value, selected, completed, n) {
  completed & is.finite(value) &
    abs(value - value[[selected]]) <= .latents_replication_tolerance(n)
}

#' Relabel the classes in their canonical order
#'
#' By decreasing size, ties by the first coefficient, as the other families
#' of mixture_regression() number their classes, so the numbering does not
#' turn on the start that won. In the Cox model the new first class becomes
#' the reference of the class intercepts (its own goes to the baseline). A
#' membership offset is tied to the class it was written for, so a fit with
#' one keeps the order of its start.
#' @param params Parameters.
#' @param posterior Rows by classes.
#' @return `params`, classes permuted.
#' @noRd
.survmix_order_classes <- function(spec, params, posterior) {
  k <- spec$n_classes
  if (k == 1L || any((spec$z_offset %||% 0) != 0)) return(params)
  tie_break <- if (nrow(params$beta) > 0L) params$beta[1L, ] else params$alpha
  order <- order(-round(colSums(posterior), 8), tie_break)
  params$beta <- params$beta[, order, drop = FALSE]
  params$log_scale <- params$log_scale[order]
  alpha <- params$alpha[order]
  params$alpha <- alpha - alpha[[1L]]
  params$log_hazard <- params$log_hazard + alpha[[1L]]
  gamma <- params$gamma[order, , drop = FALSE]
  params$gamma <- sweep(gamma, 2L, gamma[1L, ])
  params
}

#' Coordinates at a boundary of the parameter space
#'
#' Two ways an estimate of a survival mixture is not an interior maximum,
#' looked for in standardized coordinates:
#' * a class without an event of its own, the posterior weights of the events
#'   summing to less than one in it: its location (accelerated failure time)
#'   or its hazard (Cox) has run off or rests on a fraction of an event (the
#'   information on a log rate is the number of events), and its regression
#'   parameters are not estimated;
#' * a slope running off with a flat likelihood (separation, or a monotone
#'   likelihood in the Cox model: every event at one end of a predictor):
#'   its size is beyond six per standard deviation of the predictor, and a
#'   further unit, with the level of the class moved so that the rows at the
#'   end that keeps its events stay where they are and the Cox baseline
#'   updated, lowers the log likelihood by less than 0.001.
#' @param evaluation `.survmix_evaluate()` at `params`.
#' @param total_at `NULL`, or the log likelihood as a function of the
#'   parameters, for a model the survival mixture is a part of.
#' @return The positions of those coordinates in the packed vector.
#' @noRd
.survmix_boundary <- function(spec, layout, params, evaluation, total_at = NULL) {
  total_at <- total_at %||% function(moved) {
    sum(.survmix_evaluate(spec, layout, moved)$log_likelihood)
  }
  k <- spec$n_classes
  # A hazard model (Cox, piecewise, discrete time): the class level is
  # `alpha`, a larger linear predictor an earlier event.
  cox <- !identical(spec$type, "aft")
  posterior <- evaluation$posterior
  total <- sum(evaluation$log_likelihood)
  own <- which(!spec$common)
  eventless <- which(colSums(posterior * spec$status) < 1)
  flagged <- c(layout$beta[own, eventless],
               if (!spec$scale_shared) layout$scale[eventless],
               if (1L %in% eventless) layout$alpha else layout$alpha[eventless])
  flagged <- sort(unique(flagged[flagged > 0L]))
  constant <- colnames(spec$x) == "(Intercept)"
  slopes <- which(!constant)
  # One candidate per free slope: a class's own, or the shared one once.
  candidates <- do.call(rbind, lapply(slopes, function(term) {
    classes <- if (spec$common[[term]]) 1L else seq_len(k)
    data.frame(term = rep(term, length(classes)), class = classes)
  }))
  runs_off <- function(term, class) {
    value <- params$beta[term, class]
    if (abs(value) <= 6) return(FALSE)
    classes <- if (spec$common[[term]]) seq_len(k) else class
    step <- sign(value)
    column <- spec$x[, term]
    # The end of the predictor whose rows keep their events: the highest
    # hazard (Cox), the earliest location of log time (failure time).
    products <- range(column) * value
    anchor <- range(column)[[if (cox) which.max(products) else which.min(products)]]
    moved <- params
    moved$beta[term, classes] <- value + step
    if (cox) {
      level <- numeric(k)
      level[classes] <- -step * anchor
      moved$log_hazard <- moved$log_hazard + level[[1L]]
      moved$alpha <- level - level[[1L]] + moved$alpha
      # (The period logits of a discrete-time model stay where they are: the
      # rows at the anchor keep their hazards, which is what the test needs.)
      if (.survmix_has_baseline(spec)) {
        moved <- .survmix_profile_baseline(spec, moved, posterior)
      }
    } else {
      moved$beta[constant, classes] <- moved$beta[constant, classes] - step * anchor
    }
    further <- total_at(moved)
    is.finite(further) && further >= total - 1e-3
  }
  if (is.null(candidates)) return(flagged)
  running <- mapply(runs_off, candidates$term, candidates$class)
  at <- cbind(candidates$term, candidates$class)[running, , drop = FALSE]
  sort(unique(c(flagged, layout$beta[at])))
}

#' Fit a survival mixture from several starts
#'
#' The fit is computed in the standardized coordinates of
#' `.survmix_standardize()` and reported in the caller's. Every start runs a
#' short EM; the three best (`.survmix_finalists()`) then run to convergence
#' and are finished by a quasi-Newton search. `"informed"` adds a start whose
#' classes are the quantile groups of the one-regression residuals; the
#' random starts alternate between noisy versions of that split and random
#' partitions. Under `select_start = "converged"`, when none of the three
#' converged, the remaining starts are completed too.
#' @param spec The specification, in the caller's coordinates.
#' @return The fit list, without its class.
#' @noRd
.survmix_fit <- function(spec, n_starts, max_iter, tol, select_start, search) {
  raw <- spec
  spec <- .survmix_standardize(raw)
  layout <- .survmix_layout(spec)
  initial <- .survmix_initial(spec, layout)
  residuals <- .survmix_residuals(spec, initial)
  single <- spec$n_classes == 1L
  screen_iter <- min(max_iter, 50L)
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R).
  warm <- .survmix_replicate_start(spec, layout, screen_iter, tol)
  kinds <- if (!is.null(warm)) "estimates" else if (single) "residuals" else c(
    if (identical(search, "informed") || n_starts == 0L) "residuals",
    rep_len(c("noisy", "random"), n_starts))
  screened <- if (!is.null(warm)) list(warm) else lapply(kinds, function(kind) {
    weights <- .survmix_start_weights(spec, residuals, kind)
    params <- .survmix_m_step(spec, layout, initial, weights)
    .survmix_em(spec, layout, params, screen_iter, tol)
  })
  finite_value <- function(runs) {
    vapply(runs, function(run) if (run$degenerate) -Inf else run$log_likelihood,
           numeric(1))
  }
  em_converged <- vapply(screened, `[[`, logical(1), "em_converged")
  finalists <- .survmix_finalists(finite_value(screened), em_converged, select_start)
  if (length(finalists) == 0L) {
    stop(errorCondition(paste(
      "Every start degenerated: a class emptied or its scale collapsed. Fit",
      "fewer classes, share the scale (`variance = \"equal\"`) or give more starts."),
      class = "latents_no_valid_start", call = NULL))
  }
  complete <- function(run) {
    if (!run$em_converged && !run$degenerate) {
      run <- .survmix_em(spec, layout, run$params, max_iter, tol, run$iterations)
    }
    .survmix_finish(spec, layout, run)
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
                                               select_start, tie = tol * spec$n)]]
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
    .multilpa_notice(sprintf(
      "%d of %d starts degenerated (an empty class or a collapsed scale) and were set aside.",
      sum(degenerate), length(runs)), "latents_degenerate_start")
  }
  if (!best$converged) {
    warning(warningCondition(sprintf(paste(
      "The selected start did not converge: after %d EM iterations, %s.",
      "Raise `max_iter` or give more starts; a likelihood that keeps rising",
      "slowly can also mean a class or a coefficient running off."),
      best$iterations,
      if (isTRUE(best$stopped)) sprintf(paste(
        "the largest score per row in standardized coordinates is %.2g,",
        "above %.0e"), best$score, .survmix_score_tolerance) else
        "the quasi-Newton search was still improving the likelihood at its bound"),
      class = "latents_unconverged", call = NULL))
  }
  # A fit started from estimates keeps the order of their classes.
  params <- if (!is.null(warm)) best$params else .survmix_order_classes(
    spec, best$params, .survmix_evaluate(spec, layout, best$params)$posterior)
  evaluation <- .survmix_evaluate(spec, layout, params, "gradient")
  boundary <- .survmix_boundary(spec, layout, params, evaluation)
  if (length(boundary) > 0L) {
    warning(warningCondition(sprintf(paste(
      "%s at a boundary: a class has no event of its own, or a coefficient",
      "runs off with a flat likelihood (separation; in the Cox model, every",
      "event at one end of a predictor). The estimates shown are where the",
      "search stopped, not a maximum; they have no standard error, interval",
      "or test."),
      paste(paste(sprintf("`%s`", layout$names[boundary]), collapse = ", "),
            if (length(boundary) > 1L) "are" else "is")),
      class = "latents_boundary_fit", call = NULL))
  }
  replicated <- .survmix_replicated(value, selected, is_completed, spec$n)
  list(spec = raw, layout = layout, params = .survmix_raw_params(spec, params),
       working = list(spec = spec, params = params, map = .survmix_raw_map(spec, layout)),
       log_likelihood = sum(evaluation$log_likelihood),
       n_parameters = layout$n_structural,
       posterior = evaluation$posterior, prior = evaluation$prior,
       converged = best$converged, iterations = best$iterations,
       score_norm = max(abs(evaluation$gradient), 0),
       boundary = layout$names[boundary], starts = starts,
       n_best_replicated = sum(replicated))
}

#' Covariance of the estimates of a survival mixture
#'
#' The observed information is the negative Jacobian of the exact score, by
#' central differences, in every parameter: for the Cox model the baseline
#' jumps (on the log scale) are parameters too, so the covariance of the
#' coefficients is the corresponding block of the inverse of the full
#' information (for one class this is the inverse information of the partial
#' likelihood). It is differenced and inverted in the standardized
#' coordinates of the fit, where a step is a fraction of a predictor's
#' spread whatever its origin, and carried to the caller's coordinates by
#' the exact linear map between the two. The robust covariance is the
#' sandwich with the rows' scores, the OPG the inverse cross-product of the
#' scores (refused for the Cox model). Coordinates at a boundary
#' (`fit$boundary`) are held: the others' covariance is that of the model
#' with them fixed, and theirs, with that of every reported parameter that
#' depends on them, is `NA`.
#'
#' The robust covariance needs more rows than parameters. The baseline jumps
#' are not counted: the structural block of the sandwich is the sum over the
#' rows of the outer products of their scores for the structural parameters
#' after projecting out the baseline's (the efficient scores), one vector of
#' the structural dimension per row, so its rank is limited by that
#' dimension and not by the number of event times; with one class it is the
#' robust covariance of the partial likelihood.
#' @param fit The fit.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list: `theta` and `vcov` (the structural parameters), `full_theta`
#'   and `full_vcov` (with the baseline), `working` (the estimates and their
#'   covariance in standardized coordinates, with the `map` to the caller's),
#'   `vcov_type` and `score_norm`.
#' @noRd
.survmix_inference <- function(fit, vcov_type = c("observed", "robust", "opg")) {
  vcov_type <- match.arg(vcov_type)
  spec <- fit$working$spec
  layout <- fit$layout
  .survmix_refuse_opg(spec$family, vcov_type)
  working <- .survmix_pack(layout, fit$working$params)
  theta <- .survmix_pack(layout, fit$params)
  total <- function(point) {
    .survmix_evaluate(spec, layout, .survmix_unpack(layout, point), "gradient")$gradient
  }
  structural <- seq_len(layout$n_structural)
  free <- which(!layout$names %in% fit$boundary)
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(spec$n, length(intersect(free, structural)),
                               "A robust covariance", unit = "rows")
  }
  scores <- if (!identical(vcov_type, "observed")) {
    .survmix_evaluate(spec, layout, fit$working$params, "scores")$scores[, free,
                                                                         drop = FALSE]
  }
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    .inference_score_information(function(point) {
      at <- working
      at[free] <- point
      total(at)[free]
    }, working[free], 1e-5, scheme = "central", h_rule = "plus1")
  inverse <- .mixture_invert(information)
  if (identical(vcov_type, "robust") && !anyNA(inverse)) {
    inverse <- .inference_sandwich(inverse, crossprod(scores), spec$n)
  }
  # raw = map %*% working + constant: the covariance of the free coordinates
  # is carried over, and a raw parameter that involves a held one has none.
  map <- fit$working$map
  full_vcov <- map[, free, drop = FALSE] %*% inverse %*% t(map[, free, drop = FALSE])
  held <- rowSums(abs(map[, -free, drop = FALSE])) > 0
  full_vcov[held, ] <- NA_real_
  full_vcov[, held] <- NA_real_
  dimnames(full_vcov) <- list(names(theta), names(theta))
  working_vcov <- matrix(NA_real_, length(working), length(working))
  working_vcov[free, free] <- inverse
  list(theta = theta[structural], vcov = full_vcov[structural, structural, drop = FALSE],
       full_theta = theta, full_vcov = full_vcov, vcov_type = vcov_type,
       working = list(theta = working, vcov = working_vcov, map = map),
       score_norm = max(abs(total(working)), 0))
}
