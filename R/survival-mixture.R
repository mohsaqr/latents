# Mixtures of survival regressions with right censoring, fitted through
# mixture_regression(family = ): accelerated failure time models
# ("exponential", "weibull", "lognormal", "loglogistic") and the Cox model with
# a non-parametric baseline hazard ("cox"). The discrete-time model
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
# A right-censored time contributes its class survival function, an event its
# class density (AFT) or the baseline jump times the relative hazard and the
# survival function (Cox).

#' Survival families of mixture_regression()
#' @return Their names.
#' @noRd
.survmix_families <- function() {
  c("exponential", "weibull", "lognormal", "loglogistic", "cox", "discrete_survival")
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
  time <- eval(time_part, data, frame)
  event <- eval(event_part, data, frame)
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
               if (shaped) c("variance", "min_variance"))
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
                        min_variance = arguments$min_variance)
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

#' Build the specification of a continuous-time survival mixture
#'
#' One complete-case pass over the time, the event indicator and every
#' variable of the model, then the designs. An accelerated failure time model
#' keeps the intercept of `formula`; the Cox model has none (its level is the
#' baseline hazard), and the distinct event times index the baseline's jumps.
#' @param scale_shared Whether the classes share the scale of log time.
#' @param min_variance Floor on a class's squared scale, as a fraction of the
#'   variance of the log event times.
#' @return The specification list.
#' @noRd
.survmix_spec <- function(formula, data, n_classes, family, common, membership, missing,
                          scale_shared, min_variance) {
  refuse <- function(message, class = "latents_bad_data") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  response <- .survmix_response(formula, data)
  predictors <- formula
  predictors[[2L]] <- NULL
  frames <- lapply(list(predictors, membership), function(side) {
    stats::model.frame(side, data, na.action = stats::na.pass)
  })
  complete <- !is.na(response$time) & !is.na(response$status) &
    stats::complete.cases(frames[[1L]]) & stats::complete.cases(frames[[2L]])
  if (!all(complete)) {
    if (identical(missing, "error")) {
      refuse(sprintf(paste(
        "%d rows have a missing value in the time, the event indicator or a",
        "predictor. Use `missing = \"omit\"` to fit the complete rows."), sum(!complete)),
        "latents_missing_data")
    }
    message(messageCondition(sprintf(
      "%d incomplete rows were left out; %d rows are fitted.", sum(!complete),
      sum(complete)), class = "latents_rows_dropped", call = NULL))
  }
  kept <- which(complete)
  time <- response$time[kept]
  status <- response$status[kept]
  if (length(kept) < 2L) refuse("Fewer than two complete rows.")
  if (any(!is.finite(time)) || any(time <= 0)) {
    refuse("Every survival time must be positive and finite.")
  }
  if (sum(status) < 1) refuse("No event is observed: every time is censored.")
  model_data <- data[kept, , drop = FALSE]
  frame <- stats::model.frame(predictors, model_data, na.action = stats::na.fail,
                              drop.unused.levels = TRUE)
  model_terms <- stats::terms(frame)
  design <- stats::model.matrix(model_terms, frame)
  if (any(!is.finite(design))) refuse("The evaluated predictors must be finite.")
  offset <- stats::model.offset(frame) %||% rep(0, length(kept))
  common_columns <- if (is.null(common)) character() else
    .mixture_common_columns(common, model_terms, design)
  has_intercept <- "(Intercept)" %in% colnames(design)
  cox <- identical(family, "cox")
  if (!cox && !has_intercept) {
    refuse(paste(
      "An accelerated failure time model needs its intercept (the location of",
      "log time); remove `0 +` or `- 1` from `formula`."), "latents_bad_argument")
  }
  x <- if (cox) design[, colnames(design) != "(Intercept)", drop = FALSE] else design
  if (ncol(x) > 0L && qr(x)$rank < ncol(x)) {
    refuse("The predictors are collinear: the design is not of full column rank.")
  }
  membership_design <- .mixture_membership_design(membership, model_data)
  if (n_classes == 1L && ncol(membership_design$matrix) > 1L) {
    refuse("`membership` covariates need two or more classes.", "latents_bad_argument")
  }
  if (cox && n_classes > 1L && ncol(x) == 0L && ncol(membership_design$matrix) == 1L) {
    refuse(paste(
      "A Cox mixture without a predictor or a membership covariate is not",
      "identified: with a non-parametric baseline hazard, any survival curve",
      "is fitted by one class as well as by several. Add predictors, or use a",
      "parametric family."), "latents_not_identified")
  }
  event_times <- sort(unique(time[status > 0]))
  log_event_times <- log(time[status > 0])
  spread <- if (length(log_event_times) > 1L) stats::var(log_event_times) else 0
  list(family = family, type = if (cox) "cox" else "aft", n = length(kept),
       n_classes = n_classes, time = time, log_time = log(time), status = status,
       n_events = sum(status), x = x, common = colnames(x) %in% common_columns,
       offset = as.numeric(offset), z = membership_design$matrix,
       scale_shared = scale_shared,
       event_times = event_times, n_event_times = length(event_times),
       event_index = ifelse(status > 0, match(time, event_times), NA_integer_),
       last_index = findInterval(time, event_times),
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

#' Where each parameter of a survival mixture sits in the packed vector
#'
#' The packed vector holds, in order, the regression coefficients of each
#' class (a `common` coefficient once, after the classes), the log scales
#' (AFT other than exponential), the class intercepts against class 1 (Cox),
#' the membership logits, and last the log baseline jumps (Cox). `long` lists
#' the position of every class-by-parameter entry,
#' so a derivative computed per class is summed into the packed order.
#' @param spec The specification.
#' @return A list: `names`, the index matrices `beta` (terms by classes),
#'   `scale`, `alpha`, `gamma` and `hazard` (zero where a parameter is fixed),
#'   `long`, `n_structural` (all but the baseline jumps) and `regression`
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
  if (identical(spec$type, "cox") && k > 1L) {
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
  list(names = names, beta = beta, scale = scale, alpha = alpha, gamma = gamma,
       hazard = hazard, n_structural = n_structural,
       regression = sort(unique(c(beta, scale, alpha)[c(beta, scale, alpha) > 0L])),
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
                  (1 - status) * exp(log_density - log_survival)))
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
  hazard <- exp(params$log_hazard)
  cumulative <- rbind(0, matrix(apply(hazard, 2L, cumsum), nrow(hazard)))
  cumulative <- cumulative[spec$last_index + 1L, , drop = FALSE]
  relative <- exp(eta)
  jump <- params$log_hazard[ifelse(is.na(spec$event_index), 1L, spec$event_index), ,
                            drop = FALSE]
  list(log_density = spec$status * (jump + eta) - cumulative * relative,
       d_eta = spec$status - cumulative * relative, relative = relative, hazard = hazard)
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
  weighted <- weights * pieces$d_eta
  long <- c(
    as.vector(crossprod(spec$x, weighted)),
    if (identical(spec$type, "aft")) colSums(weights * pieces$d_log_scale) else numeric(k),
    colSums(weighted)[-1L],
    if (is.null(prior)) numeric(length(layout$gamma)) else
      as.vector(t(crossprod(spec$z, (weights - prior)[, -1L, drop = FALSE]))),
    if (identical(spec$type, "cox")) {
      as.vector(.survmix_event_sums(weights, spec$event_index, spec$n_event_times) -
                  pieces$hazard * .survmix_risk_sums(weights * pieces$relative,
                                                     spec$last_index, spec$n_event_times))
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
  weighted <- posterior * pieces$d_eta
  per_class <- function(block) do.call(cbind, lapply(seq_len(k), block))
  long <- cbind(
    per_class(function(class) spec$x * weighted[, class]),
    if (identical(spec$type, "aft")) posterior * pieces$d_log_scale else
      matrix(0, spec$n, k),
    weighted[, -1L, drop = FALSE],
    # Membership logits: term by term, each over the classes after the first.
    do.call(cbind, lapply(seq_len(ncol(spec$z)), function(term) {
      (posterior - prior)[, -1L, drop = FALSE] * spec$z[, term]
    })),
    if (identical(spec$type, "cox")) {
      times <- seq_len(spec$n_event_times)
      at_risk <- outer(spec$last_index, times, ">=")
      own <- outer(spec$event_index, times, function(index, time) {
        !is.na(index) & index == time
      })
      per_class(function(class) {
        posterior[, class] * (own - at_risk * tcrossprod(pieces$relative[, class],
                                                         pieces$hazard[, class]))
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
  at_risk <- rowSums(.survmix_risk_sums(weights * exp(eta), spec$last_index,
                                        spec$n_event_times))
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
  if (q == 1L) {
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
      state$value <- -sum(weights * log_prior) / spec$n
      state$gradient <- -as.vector(t(crossprod(
        spec$z, (weights - exp(log_prior))[, -1L, drop = FALSE]))) / spec$n
    }
    state
  }
  fitted <- stats::optim(as.vector(gamma[-1L, , drop = FALSE]),
                         function(free) evaluate(free)$value,
                         function(free) evaluate(free)$gradient, method = "BFGS",
                         control = list(maxit = 50L, reltol = 1e-12))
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
  cox <- identical(spec$type, "cox")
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
      state$value <- -sum(weights * pieces$log_density) / spec$n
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
  cumulative <- c(0, cumsum(exp(params$log_hazard[, 1L])))[spec$last_index + 1L]
  cumulative * exp(eta) - spec$status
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

#' Run EM from given parameters
#'
#' Stops when the log likelihood per row changes by less than `tol`, at
#' `max_iter`, or when the start degenerates: a class empties or, for an
#' accelerated failure time model, its scale collapses under the floor.
#' @return A list: `params`, `log_likelihood`, `iterations`, `converged`,
#'   `degenerate`.
#' @noRd
.survmix_em <- function(spec, layout, params, max_iter, tol, iterations = 0L) {
  previous <- -Inf
  converged <- FALSE
  degenerate <- FALSE
  current <- .survmix_evaluate(spec, layout, params)
  total <- sum(current$log_likelihood)
  # EM is sequential: each iteration starts from the previous one's estimate.
  while (iterations < max_iter) {
    params <- .survmix_m_step(spec, layout, params, current$posterior)
    iterations <- iterations + 1L
    current <- .survmix_evaluate(spec, layout, params)
    previous <- total
    total <- sum(current$log_likelihood)
    degenerate <- !is.finite(total) ||
      min(colMeans(current$posterior)) < 1e-6 ||
      (identical(spec$type, "aft") && !identical(spec$family, "exponential") &&
         min(params$log_scale) < spec$min_log_scale)
    if (degenerate) break
    if (abs(total - previous) < tol * spec$n) {
      converged <- TRUE
      break
    }
  }
  list(params = params, log_likelihood = total, iterations = iterations,
       converged = converged || spec$n_classes == 1L && iterations > 0L,
       degenerate = degenerate)
}

#' Quasi-Newton finish on the log likelihood itself
#'
#' EM approaches the maximum linearly; from where it stops, a quasi-Newton
#' search on the log likelihood with its exact gradient brings the score to
#' zero. The result is kept only if the log likelihood did not decrease.
#' @return The EM result, with `params` and `log_likelihood` updated.
#' @noRd
.survmix_finish <- function(spec, layout, result) {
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
  fitted <- stats::optim(.survmix_pack(layout, result$params),
                         function(theta) evaluate(theta)$value,
                         function(theta) evaluate(theta)$gradient, method = "BFGS",
                         control = list(maxit = 500L, reltol = 1e-15))
  improved <- is.finite(fitted$value) && -fitted$value * spec$n >= result$log_likelihood
  if (improved) {
    result$params <- .survmix_unpack(layout, fitted$par)
    result$log_likelihood <- -fitted$value * spec$n
  }
  result
}

#' Fit a survival mixture from several starts
#'
#' Every start runs a short EM; the three best then run to convergence and
#' are finished by a quasi-Newton search. `"informed"` adds a start whose
#' classes are the quantile groups of the one-regression residuals; the
#' random starts alternate between noisy versions of that split and random
#' partitions.
#' @return The fit list, without its class.
#' @noRd
.survmix_fit <- function(spec, n_starts, max_iter, tol, select_start, search) {
  layout <- .survmix_layout(spec)
  initial <- .survmix_initial(spec, layout)
  residuals <- .survmix_residuals(spec, initial)
  single <- spec$n_classes == 1L
  kinds <- if (single) "residuals" else c(
    if (identical(search, "informed") || n_starts == 0L) "residuals",
    rep_len(c("noisy", "random"), n_starts))
  screen_iter <- min(max_iter, 50L)
  screened <- lapply(kinds, function(kind) {
    weights <- .survmix_start_weights(spec, residuals, kind)
    params <- .survmix_m_step(spec, layout, initial, weights)
    .survmix_em(spec, layout, params, screen_iter, tol)
  })
  value <- vapply(screened, function(run) {
    if (run$degenerate) -Inf else run$log_likelihood
  }, numeric(1))
  completed <- utils::head(order(-value, seq_along(value)), 3L)
  completed <- completed[is.finite(value[completed])]
  if (length(completed) == 0L) {
    stop(errorCondition(paste(
      "Every start degenerated: a class emptied or its scale collapsed. Fit",
      "fewer classes, share the scale (`variance = \"equal\"`) or give more starts."),
      class = "latents_no_valid_start", call = NULL))
  }
  runs <- screened
  runs[completed] <- lapply(screened[completed], function(run) {
    if (!run$converged) {
      run <- .survmix_em(spec, layout, run$params, max_iter, tol, run$iterations)
    }
    .survmix_finish(spec, layout, run)
  })
  value <- vapply(runs, function(run) {
    if (run$degenerate) -Inf else run$log_likelihood
  }, numeric(1))
  is_completed <- seq_along(runs) %in% completed & is.finite(value)
  converged <- vapply(runs, `[[`, logical(1), "converged")
  eligible <- is_completed & (converged | !identical(select_start, "converged"))
  if (!any(eligible)) eligible <- is_completed
  if (!any(eligible)) {
    stop(errorCondition(
      "Every start degenerated on the way to convergence; give more starts.",
      class = "latents_no_valid_start", call = NULL))
  }
  selected <- which(eligible)[[which.max(value[eligible])]]
  degenerate <- vapply(runs, `[[`, logical(1), "degenerate")
  starts <- data.frame(
    start = seq_along(runs), kind = kinds, log_likelihood = ifelse(degenerate, NA, value),
    converged = converged & !degenerate,
    iterations = vapply(runs, `[[`, integer(1), "iterations"),
    stage = ifelse(is_completed | (converged & !degenerate), "completed", "screened"),
    degenerate = degenerate,
    selected = seq_along(runs) == selected, stringsAsFactors = FALSE)
  best <- runs[[selected]]
  if (any(degenerate)) {
    message(messageCondition(sprintf(
      "%d of %d starts degenerated (an empty class or a collapsed scale) and were set aside.",
      sum(degenerate), length(runs)), class = "latents_degenerate_start", call = NULL))
  }
  if (!best$converged) {
    warning(warningCondition(sprintf(paste(
      "The selected start did not converge in %d iterations; raise `max_iter`",
      "or loosen `tol`."), max_iter), class = "latents_unconverged", call = NULL))
  }
  evaluation <- .survmix_evaluate(spec, layout, best$params, "gradient")
  structural <- seq_len(layout$n_structural)
  list(spec = spec, layout = layout, params = best$params,
       log_likelihood = sum(evaluation$log_likelihood),
       n_parameters = layout$n_structural,
       posterior = evaluation$posterior, prior = evaluation$prior,
       converged = best$converged, iterations = best$iterations,
       score_norm = max(abs(evaluation$gradient[structural]), 0),
       starts = starts,
       n_best_replicated = sum(starts$stage == "completed" & value >= value[[selected]] -
                                 1e-6 * max(1, abs(value[[selected]]))))
}

#' Covariance of the estimates of a survival mixture
#'
#' The observed information is the negative Jacobian of the exact score, by
#' central differences, in every parameter: for the Cox model the baseline
#' jumps (on the log scale) are parameters too, so the covariance of the
#' coefficients is the corresponding block of the inverse of the full
#' information (for one class this is the inverse information of the partial
#' likelihood). The robust covariance is the sandwich with the rows' scores,
#' the OPG the inverse cross-product of the scores (refused for the Cox
#' model).
#' @param fit The fit.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list: `theta` and `vcov` (the structural parameters), `full_theta`
#'   and `full_vcov` (with the baseline), `vcov_type` and `score_norm`.
#' @noRd
.survmix_inference <- function(fit, vcov_type = c("observed", "robust", "opg")) {
  vcov_type <- match.arg(vcov_type)
  spec <- fit$spec
  layout <- fit$layout
  .survmix_refuse_opg(spec$family, vcov_type)
  theta <- .survmix_pack(layout, fit$params)
  total <- function(point) {
    .survmix_evaluate(spec, layout, .survmix_unpack(layout, point), "gradient")$gradient
  }
  structural <- seq_len(layout$n_structural)
  scores <- if (!identical(vcov_type, "observed")) {
    .survmix_evaluate(spec, layout, fit$params, "scores")$scores
  }
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(spec$n, length(theta), "A robust covariance",
                               unit = "rows")
  }
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    .inference_score_information(total, theta, 1e-5, scheme = "central",
                                 h_rule = "plus1")
  full_vcov <- .mixture_invert(information)
  if (identical(vcov_type, "robust") && !anyNA(full_vcov)) {
    full_vcov <- .inference_sandwich(full_vcov, crossprod(scores), spec$n)
  }
  dimnames(full_vcov) <- list(names(theta), names(theta))
  list(theta = theta[structural], vcov = full_vcov[structural, structural, drop = FALSE],
       full_theta = theta, full_vcov = full_vcov, vcov_type = vcov_type,
       score_norm = max(abs(total(theta)), 0))
}
