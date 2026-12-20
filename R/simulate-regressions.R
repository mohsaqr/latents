# simulate() for the regression families added after the single-outcome
# mixture regression and the growth mixture: regressions with known classes,
# two-part growth mixtures, mixtures of survival regressions and regressions
# with several outcomes.
#
# Every draw is on the fitted design (rows, persons, predictors, membership
# covariates and known classes as fitted) at the fitted parameters: each
# unit's class from its membership probabilities (the prior, not the
# posterior), then its outcomes from the class's model. A model with one
# outcome column returns one column per draw (`sim_1`, `sim_2`, ...), as the
# single-outcome regression does; a survival mixture (a time and an event
# indicator) and a regression with several outcomes return the draws stacked,
# with the classes they were drawn from.

#' Check `nsim` and `seed` of a regression's simulate()
#' @param nsim,seed As given.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.latents_simulate_check <- function(nsim, seed) {
  .latents_require("`nsim` must be a single positive integer" = .mixture_is_count(nsim))
  .multilpa_check_seed(seed)
  invisible(NULL)
}

#' Draws of one outcome column, one column per draw
#' @param nsim Number of draws.
#' @param seed `NULL` or a seed.
#' @param draw A function of no argument returning one outcome vector.
#' @return A data frame with the columns `sim_1`, ..., one row per fitted row.
#' @noRd
.latents_simulate_columns <- function(nsim, seed, draw) {
  .latents_simulate_check(nsim, seed)
  .mixture_with_seed(seed, {
    draws <- lapply(seq_len(nsim), function(i) draw())
    stats::setNames(as.data.frame(draws, stringsAsFactors = FALSE),
                    paste0("sim_", seq_len(nsim)))
  })
}

#' Draws of several columns, stacked
#' @param nsim Number of draws.
#' @param seed `NULL` or a seed.
#' @param draw A function of no argument returning one data frame.
#' @return The data frames stacked, with `sim` (the draw, `1..nsim`) first.
#' @noRd
.latents_simulate_stacked <- function(nsim, seed, draw) {
  .latents_simulate_check(nsim, seed)
  .mixture_with_seed(seed, {
    draws <- lapply(seq_len(nsim), function(sim) {
      drawn <- draw()
      cbind(data.frame(sim = rep(sim, nrow(drawn))), drawn)
    })
    out <- do.call(rbind, draws)
    row.names(out) <- NULL
    out
  })
}

# ---------------------------------------------------------------------------
# Known classes.

#' One simulated outcome vector from a regression with known classes
#'
#' The known classes are observed: each person keeps their own, and their
#' latent class and outcomes are drawn from their known class's mixture (its
#' view, an ordinary fit at the joint estimates), on that known class's rows.
#' @param object A `latents_known_mixture` fit.
#' @return One value per fitted row, in the order of the data.
#' @noRd
.mixture_known_draw <- function(object) {
  drawn <- lapply(object$views, function(view) {
    if (inherits(view, "latents_growth_mixture")) return(.growth_draw(view))
    if (inherits(view, "latents_mixture_regression")) return(.mixture_draw(view))
    stop(errorCondition(paste(
      "simulate() is not implemented for the kind of model fitted within the",
      "known classes of this fit."),
      class = "latents_unsupported_simulation", call = NULL))
  })
  rows <- unlist(lapply(object$views, function(view) view$spec$kept_rows),
                 use.names = FALSE)
  # c() keeps a factor outcome a factor: the views share its levels.
  do.call(c, unname(drawn))[order(rows)]
}

#' @noRd
#' @export
simulate.latents_known_mixture <- function(object, nsim = 1, seed = NULL, ...) {
  .latents_simulate_columns(nsim, seed, function() .mixture_known_draw(object))
}

# ---------------------------------------------------------------------------
# Two-part growth mixture.

#' One simulated vector of amounts from a two-part growth mixture
#'
#' Each person's class is drawn from their membership probabilities and the
#' random effects of both parts jointly from the class's normal distribution
#' (`b = L_k u`). Every fitted row then has both parts: whether there is any
#' amount, Bernoulli at the binary part's linear predictor (logit or probit),
#' and the amount where there is one, normal at the continuous part's linear
#' predictor with the class's (or the occasion's) residual variance, on the
#' log scale under `positive = "lognormal"`. The row's outcome is zero
#' without an amount.
#'
#' Under `positive = "normal"` the model of the amounts is a normal
#' distribution, which gives negative amounts a probability: a draw with an
#' amount that is not positive is no two-part outcome and is refused.
#' @param object A `latents_growth_two_part` fit.
#' @return One amount per fitted row, in the fitted order.
#' @noRd
.tp_draw <- function(object) {
  spec <- object$spec
  params <- object$params
  base <- spec$base
  n <- base$n
  n_persons <- spec$n_groups
  # Both parts of every row: the binary rows first, then the continuous ones.
  full <- .tp_restack(spec, base, with_response = FALSE)
  classes <- .latents_draw_rows(exp(.mixture_log_softmax(spec$w, params$gamma)))
  factors <- .gi_factors(spec, params)
  standard <- matrix(stats::rnorm(n_persons * spec$n_random), n_persons, spec$n_random)
  effects <- standard
  invisible(lapply(seq_len(spec$n_classes), function(k) {
    members <- which(classes == k)
    effects[members, ] <<- standard[members, , drop = FALSE] %*% t(factors[[k]])
  }))
  person <- full$group_index
  at <- cbind(seq_len(full$n), classes[person])
  fixed <- .mixture_linear_predictors(full, params)
  eta <- fixed[at] + rowSums(full$random_design * effects[person, , drop = FALSE])
  binary <- full$part_binary
  any_amount <- stats::rbinom(n, 1L, .mixture_inverse_link(eta[binary], .mixture_link(spec)))
  variance <- .gi_dispersion(full, params, fixed)[at][!binary]
  level <- stats::rnorm(n, eta[!binary], sqrt(variance))
  amount <- if (identical(spec$positive, "lognormal")) exp(level) else level
  if (any(amount[any_amount == 1L] <= 0)) {
    stop(errorCondition(paste(
      "simulate() drew an amount that is not positive: under `positive =",
      "\"normal\"` the model of the amounts is a normal distribution, which gives",
      "negative amounts a probability, and such a draw is no two-part outcome.",
      "Another `seed` may draw none; `positive = \"lognormal\"` never does."),
      class = "latents_unsupported_simulation", call = NULL))
  }
  ifelse(any_amount == 1L, amount, 0)
}

#' @noRd
#' @export
simulate.latents_growth_two_part <- function(object, nsim = 1, seed = NULL, ...) {
  .latents_simulate_columns(nsim, seed, function() .tp_draw(object))
}

# ---------------------------------------------------------------------------
# Survival mixture.

#' The censoring distribution of the fitted times
#'
#' The product-limit estimate of the distribution of the censoring times,
#' with the censored times as its events (Kaplan and Meier, 1958): at a time
#' with `d` events and `c` censored times among the `r` rows still at risk,
#' an event comes before a censoring, so the censoring hazard is
#' `c / (r - d)`. Mass the estimate leaves beyond the last censored time
#' (the largest time is an event) is placed at the largest fitted time, the
#' end of the follow-up the data show.
#' @param time,status The fitted times and event indicators.
#' @return A list: `time` (the distinct fitted times, increasing) and
#'   `cumulative` (the probability of a censoring time at or before each;
#'   the last is 1).
#' @noRd
.survmix_censoring <- function(time, status) {
  times <- sort(unique(time))
  index <- match(time, times)
  events <- tabulate(index[status > 0], length(times))
  censored <- tabulate(index[status == 0], length(times))
  at_risk <- rev(cumsum(rev(events + censored)))
  exposed <- at_risk - events
  hazard <- ifelse(exposed > 0, censored / pmax(exposed, 1), 0)
  cumulative <- 1 - cumprod(1 - hazard)
  cumulative[length(cumulative)] <- 1
  list(time = times, cumulative = cumulative)
}

#' One simulated data set of times and event indicators from a survival mixture
#'
#' Each row's class is drawn from its membership probabilities and its time
#' to the event from the class's model at the row's predictors: `log T =
#' eta_k + sigma_k e` with `e` the family's error (accelerated failure time),
#' or the time at which the class's cumulative hazard `H0(t) exp(eta_k)`, a
#' step function with a jump at every fitted event time, first reaches a
#' standard exponential draw (Cox; beyond the last jump there is no event).
#'
#' The model does not describe the censoring, so the censoring times are
#' those of the conditional bootstrap for censored data (Davison and Hinkley,
#' 1997, Algorithm 3.1): a row whose fitted time is censored keeps it as its
#' censoring time; a row with an event has a censoring time drawn from the
#' product-limit estimate of the censoring distribution
#' (`.survmix_censoring()`) given that it is later than the row's time. The
#' drawn time is the earlier of the two, an event when the event's time is
#' not the later.
#' @param object A `latents_survival_mixture` fit.
#' @return A data frame, one row per fitted row: `row` (the row of the
#'   data), `time`, `status` (1 an event, 0 a censored time) and
#'   `true_class`.
#' @references Davison, A. C., & Hinkley, D. V. (1997). Bootstrap methods and
#'   their application. Cambridge University Press. Kaplan, E. L., & Meier,
#'   P. (1958). Nonparametric estimation from incomplete observations.
#'   Journal of the American Statistical Association, 53, 457-481.
#' @noRd
.survmix_draw <- function(object) {
  spec <- object$spec
  params <- object$params
  n <- spec$n
  classes <- .latents_draw_rows(exp(.survmix_log_prior(spec, params)))
  eta <- (spec$x %*% params$beta + spec$offset +
            matrix(params$alpha, n, spec$n_classes, byrow = TRUE))[cbind(seq_len(n), classes)]
  event_time <- if (identical(spec$type, "aft")) {
    error <- switch(spec$family,
      exponential = , weibull = log(stats::rexp(n)),
      lognormal = stats::rnorm(n),
      loglogistic = stats::rlogis(n))
    exp(eta + exp(params$log_scale[classes]) * error)
  } else {
    # The classes share the baseline's jumps.
    cumulative <- cumsum(exp(params$log_hazard[, 1L]))
    reached <- findInterval(stats::rexp(n) / exp(eta), cumulative, left.open = TRUE) + 1L
    c(spec$event_times, Inf)[reached]
  }
  censoring <- .survmix_censoring(spec$time, spec$status)
  # A censoring time later than the row's own: uniform on the part of the
  # censoring distribution beyond it.
  before <- censoring$cumulative[match(spec$time, censoring$time)]
  position <- before + stats::runif(n) * (1 - before)
  later <- pmin(findInterval(position, censoring$cumulative, left.open = TRUE) + 1L,
                length(censoring$time))
  censoring_time <- ifelse(spec$status > 0, censoring$time[later], spec$time)
  data.frame(row = spec$kept_rows, time = pmin(event_time, censoring_time),
             status = as.numeric(event_time <= censoring_time), true_class = classes)
}

#' @noRd
#' @export
simulate.latents_survival_mixture <- function(object, nsim = 1, seed = NULL, ...) {
  .latents_simulate_stacked(nsim, seed, function() .survmix_draw(object))
}

# ---------------------------------------------------------------------------
# Several outcomes.

#' Residuals of the Gaussian block, drawn for every unit in its class
#'
#' A unit's stacked Gaussian rows have, in class k, the covariance
#' `V = Z G_k Z' + R_k` of R/growth-multitrajectory.R (the random effects of
#' the outcomes and the residual covariance between outcomes of one
#' occasion): the residuals are `u' chol(V)` with `u` standard normal, one
#' factor per pattern of rows and class.
#' @param block The block of the specification.
#' @param values The block's covariance parameters (`.mtraj_unpack()`).
#' @param classes Each unit's class.
#' @return One residual per stacked row of the block.
#' @noRd
.mtraj_draw <- function(block, values, classes) {
  residual <- numeric(nrow(block$stacked))
  invisible(lapply(block$patterns, function(pattern) {
    size <- length(pattern$member)
    lapply(seq_len(block$n_classes), function(class) {
      members <- which(classes[pattern$units] == class)
      if (length(members) == 0L) return(NULL)
      sigma <- values$sigma[[class]]
      covariance <- sigma[pattern$sigma, pattern$sigma, drop = FALSE] * pattern$same
      if (block$n_random > 0L) {
        covariance <- covariance + pattern$z %*% tcrossprod(values$g[[class]], pattern$z)
      }
      standard <- matrix(stats::rnorm(length(members) * size), length(members), size)
      residual[pattern$rows[members, , drop = FALSE]] <<- standard %*% chol(covariance)
      NULL
    })
  }))
  residual
}

#' One simulated data set from a mixture regression with several outcomes
#'
#' Each unit's class is drawn from its membership probabilities. An outcome
#' outside the Gaussian block is drawn row by row from its own regression in
#' the unit's class, as a single-outcome regression's is. The outcomes of
#' the block (with random effects, or a residual covariance between
#' outcomes) are their linear predictors plus residuals drawn jointly within
#' the unit (`.mtraj_draw()`).
#' @param object A `latents_multivariate_regression` fit.
#' @return A data frame, one row per fitted row of the data: `row`, one
#'   column per outcome (`NA` where the row has no observation of the
#'   outcome) and `true_class`.
#' @noRd
.mvr_draw <- function(object) {
  spec <- object$spec
  params <- object$params
  taken <- intersect(c("sim", "row", "true_class"), spec$outcome_names)
  if (length(taken) > 0L) {
    stop(errorCondition(sprintf(paste(
      "simulate() returns the columns `sim`, `row` and `true_class` beside the",
      "outcomes, and an outcome is named %s. Name the formulas of the list",
      "otherwise and refit."), paste(sprintf("`%s`", taken), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  classes <- .latents_draw_rows(exp(.mixture_log_softmax(spec$structure$w, params$gamma)))
  block <- spec$block
  residual <- if (!is.null(block)) .mtraj_draw(block, params$block, classes)
  drawn <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    own <- params$outcomes[[name]]
    row_class <- classes[outcome$unit_index]
    values <- if (isTRUE(outcome$in_block)) {
      member <- match(name, block$members)
      eta <- .mixture_linear_predictors(outcome, own)[cbind(seq_len(outcome$n), row_class)]
      noise <- numeric(outcome$n)
      noise[block$position[[member]]] <- residual[block$at[[member]]]
      eta + noise
    } else {
      stopifnot("random effects belong to the Gaussian block" =
                  is.null(outcome$random_design))
      .mixture_draw_outcome(outcome, own, row_class)
    }
    # Missing values of the type of the draw (a factor keeps its levels).
    column <- values[rep(NA_integer_, length(spec$kept_rows))]
    column[match(outcome$kept_rows, spec$kept_rows)] <- values
    column
  })
  out <- data.frame(row = spec$kept_rows)
  out[spec$outcome_names] <- drawn
  out$true_class <- classes[spec$unit_of_row]
  out
}

#' @noRd
#' @export
simulate.latents_multivariate_regression <- function(object, nsim = 1, seed = NULL, ...) {
  .latents_simulate_stacked(nsim, seed, function() .mvr_draw(object))
}
