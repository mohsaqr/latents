# simulate() for the fit families added after the profile, class and
# transition models: continuous-time transition models, factor mixtures of
# categorical indicators and structural factor mixtures.
#
# Each draw here returns what `.latents_simulate_once()` (R/simulate.R) reads:
# the drawn indicators, each row's class, and no group class. The stacking of
# the data sets, the seed, the sample size `n` and the types of the drawn
# columns are those of every other model.

#' Draw from a continuous-time transition model
#'
#' Each person's first state is drawn from the fitted initial probabilities;
#' each later state from the row of `exp(Q d)` of the state before, `Q` the
#' fitted intensity matrix at the covariates of the observation that starts
#' the gap and `d` the gap to the next observation (the transition
#' probabilities the fit's own likelihood uses); each indicator from its
#' state's fitted distribution. The observation times and the transition
#' covariates are kept as fitted. A person none of whose rows observed an
#' indicator was left out of the fit and has no chain: their indicators and
#' their state are `NA`.
#' @param object A `multilpa_ct_lta` fit.
#' @param design The fitted data.
#' @return A list with `data` (the indicators), `profile` (each row's state)
#'   and `group_class` (`NULL`).
#' @noRd
.lta_ct_simulate <- function(object, design) {
  spec <- object$spec
  fitted <- object$design
  layout <- fitted$layout
  n_profiles <- spec$n_profiles
  n_units <- fitted$n_units
  parameters <- .lta_ct_unpack(unname(object$coefficients), spec)
  # Patterns (covariate values and gap) by origin + (destination - 1) K.
  probabilities <- .lta_ct_transitions(parameters$intensity, fitted, n_profiles,
                                       derivatives = FALSE)$probabilities
  states <- matrix(NA_integer_, n_units, layout$n_occasions)
  states[, 1L] <- .latents_draw_rows(matrix(parameters$initial, n_units, n_profiles,
                                            byrow = TRUE))
  # Each occasion's state depends on the one before: the draw is vectorized
  # over persons and sequential over occasions.
  invisible(lapply(seq_len(layout$n_occasions - 1L), function(step) {
    pattern <- fitted$interval_pattern[, step]
    moving <- which(!is.na(pattern))
    if (length(moving) == 0L) return(NULL)
    origin <- states[moving, step]
    rows <- vapply(seq_len(n_profiles), function(destination) {
      probabilities[cbind(pattern[moving], origin + (destination - 1L) * n_profiles)]
    }, numeric(length(moving)))
    states[moving, step + 1L] <<- .latents_draw_rows(
      matrix(rows, length(moving), n_profiles))
  }))
  observed <- !is.na(layout$slot)
  rows <- fitted$rows[layout$slot[observed]]
  profile <- rep(NA_integer_, nrow(design))
  profile[rows] <- states[observed]
  drawn_profile <- profile[rows]
  n_drawn <- length(rows)
  continuous <- lapply(seq_along(spec$continuous), function(item) {
    values <- rep(NA_real_, nrow(design))
    values[rows] <- stats::rnorm(n_drawn, parameters$means[drawn_profile, item],
                                 sqrt(parameters$variances[drawn_profile, item]))
    values
  })
  categorical <- lapply(seq_along(spec$categorical), function(item) {
    labels <- object$categorical_levels[[spec$categorical[item]]]
    codes <- rep(NA_integer_, nrow(design))
    codes[rows] <- .latents_draw_rows(
      parameters$response_probabilities[[item]][drawn_profile, , drop = FALSE])
    factor(labels[codes], levels = labels)
  })
  data <- as.data.frame(stats::setNames(c(continuous, categorical),
                                        c(spec$continuous, spec$categorical)),
                        optional = TRUE, stringsAsFactors = FALSE)
  list(data = data, profile = profile, group_class = NULL)
}

#' Draw from a factor mixture of categorical indicators
#'
#' Each row's profile is drawn from the fitted proportions, its factor from
#' the profile's normal distribution (mean `alpha_k`, variance `psi_k`), and
#' each indicator from its family at `lambda_jk f`: a binary or ordinal
#' response from the category probabilities of the fit's own item response
#' function (`.fmc_density()`), a count from the Poisson distribution with
#' log mean `nu_jk + lambda_jk f`.
#' @param object A `latents_fmm_categorical` fit.
#' @param design The fitted data.
#' @return A list with `data` (the indicators), `profile` (each row's
#'   profile) and `group_class` (`NULL`).
#' @noRd
.fmc_simulate <- function(object, design) {
  spec <- object$spec
  parameters <- object$parameters
  n <- nrow(design)
  profile <- .latents_draw_rows(matrix(exp(parameters$log_pi), n, spec$n_profiles,
                                       byrow = TRUE))
  f <- stats::rnorm(n, parameters$means[profile], sqrt(parameters$variances[profile]))
  values <- lapply(seq_len(spec$n_items), function(item) {
    linear <- parameters$loadings[profile, item] * f
    thresholds <- parameters$thresholds[[item]]
    if (identical(spec$family[item], "count")) {
      return(stats::rpois(n, exp(linear + thresholds[profile, 1L])))
    }
    categories <- seq_len(spec$n_categories[item])
    codes <- integer(n)
    # The thresholds are a profile's own: one block of rows per profile.
    invisible(lapply(seq_len(spec$n_profiles), function(k) {
      members <- which(profile == k)
      if (length(members) == 0L) return(NULL)
      log_probability <- vapply(categories, function(category) {
        .fmc_density(spec$family[item], spec$ordinal_model,
                     rep(category, length(members)),
                     matrix(linear[members], ncol = 1L),
                     thresholds[k, ])$log_density[, 1L]
      }, numeric(length(members)))
      codes[members] <<- .latents_draw_rows(
        matrix(exp(log_probability), length(members), length(categories)))
    }))
    labels <- object$categorical_levels[[spec$items[item]]]
    factor(labels[codes], levels = labels)
  })
  data <- as.data.frame(stats::setNames(values, spec$items), optional = TRUE,
                        stringsAsFactors = FALSE)
  list(data = data, profile = profile, group_class = NULL)
}

#' A square root of a positive semidefinite matrix
#' @param covariance A symmetric positive semidefinite matrix (a factor
#'   covariance; a factor with no residual variance has a zero row).
#' @return A matrix `R` with `R R' = covariance`.
#' @noRd
.latents_psd_root <- function(covariance) {
  if (nrow(covariance) == 0L) return(covariance)
  decomposition <- eigen(covariance, symmetric = TRUE)
  decomposition$vectors %*% diag(sqrt(pmax(decomposition$values, 0)), nrow(covariance))
}

#' Draw from a structural factor mixture
#'
#' Each row's profile is drawn from the multinomial logit of its membership
#' covariates, and its indicators from the profile's structural equations at
#' its own covariates (the notation of R/factor-mixture-structural.R):
#' `zeta ~ N(0, Psi_k)`, `eta = (I - B_k)^-1 (alpha_k + Gamma_k x + zeta)`,
#' `y = nu_k + Lambda_k eta + K_k x + epsilon`, `epsilon ~ N(0, Theta_k)`.
#' The covariates are kept as fitted.
#' @param object A `latents_fmm_structural` fit.
#' @param design The fitted data.
#' @return A list with `data` (the indicators), `profile` (each row's
#'   profile) and `group_class` (`NULL`).
#' @noRd
.fms_simulate <- function(object, design) {
  spec <- object$spec
  parts <- .fms_unpack(object$coefficients, spec)
  n <- nrow(design)
  numeric_matrix <- function(columns) {
    values <- as.matrix(design[columns])
    storage.mode(values) <- "double"
    values
  }
  x <- numeric_matrix(spec$covariates)
  prior <- exp(.fms_log_prior(parts$logit, cbind(1, numeric_matrix(spec$membership))))
  profile <- .latents_draw_rows(prior)
  y <- matrix(NA_real_, n, spec$d, dimnames = list(NULL, spec$vars))
  invisible(lapply(seq_len(spec$k), function(k) {
    members <- which(profile == k)
    m <- length(members)
    if (m == 0L) return(NULL)
    part <- parts$profiles[[k]]
    covariates <- x[members, , drop = FALSE]
    zeta <- matrix(stats::rnorm(m * spec$q), m, spec$q) %*% t(.latents_psd_root(part$psi))
    structural <- sweep(covariates %*% t(matrix(part$gamma, spec$q, spec$px)) + zeta,
                        2L, part$alpha, "+")
    eta <- structural %*% t(part$a)
    noise <- sweep(matrix(stats::rnorm(m * spec$d), m, spec$d), 2L, sqrt(part$theta), "*")
    y[members, ] <<- sweep(eta %*% t(part$lambda) +
                             covariates %*% t(matrix(part$kappa, spec$d, spec$px)),
                           2L, part$nu, "+") + noise
  }))
  list(data = as.data.frame(y), profile = profile, group_class = NULL)
}

#' @rdname latents-simulate
#' @export
simulate.multilpa_ct_lta <- function(object, nsim = 1, seed = NULL, n = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "simulate()",
                                 "It takes `nsim`, `seed` and `n`.")
  .latents_simulate(object, nsim, seed, n)
}

#' @rdname latents-simulate
#' @export
simulate.latents_fmm_categorical <- simulate.multilpa_ct_lta

#' @rdname latents-simulate
#' @export
simulate.latents_fmm_structural <- simulate.multilpa_ct_lta

#' Refuse a fit family simulate() has no draw for
#'
#' A classed refusal in place of the generic's "no applicable method": the
#' several-outcome regressions, the integrated and two-part growth models and
#' the regressions with known classes have no draw yet; a survival mixture
#' describes the time to an event and not the censoring a data set also needs.
#' @param object A fitted model.
#' @param nsim,seed,... Unused.
#' @return Nothing: raises `latents_unsupported_simulation`.
#' @noRd
.latents_simulate_unsupported <- function(object, nsim = 1, seed = NULL, ...) {
  reason <- if (inherits(object, "latents_survival_mixture")) {
    paste("a mixture of survival models: a draw needs a censoring distribution,",
          "which the model does not describe")
  } else if (inherits(object, "latents_multivariate_regression")) {
    "a mixture regression with several outcomes"
  } else if (inherits(object, "latents_fmm_two_level")) {
    "a two-level factor mixture"
  } else if (inherits(object, "latents_sequential_growth")) {
    "a mixture with a class variable per outcome"
  } else if (inherits(object, "latents_growth_two_part")) {
    "a two-part growth mixture"
  } else {
    "a mixture regression with known classes"
  }
  stop(errorCondition(sprintf("simulate() is not implemented for %s.", reason),
                      class = "latents_unsupported_simulation", call = NULL))
}

#' @noRd
#' @export
simulate.latents_multivariate_regression <- .latents_simulate_unsupported

#' @noRd
#' @export
simulate.latents_sequential_growth <- .latents_simulate_unsupported

#' @noRd
#' @export
simulate.latents_fmm_two_level <- .latents_simulate_unsupported

#' @noRd
#' @export
simulate.latents_growth_two_part <- .latents_simulate_unsupported

#' @noRd
#' @export
simulate.latents_survival_mixture <- .latents_simulate_unsupported

#' @noRd
#' @export
simulate.latents_known_mixture <- .latents_simulate_unsupported

#' One simulated outcome vector from a growth mixture with integrated random
#' effects
#'
#' Each person's class is drawn from their membership probabilities, their
#' random effects from the class's normal distribution (`b = L_k u`, `u`
#' standard normal and `L_k` the class's Cholesky factor), and each outcome
#' from the family at `eta = x' beta_k + c' beta_c + z' b`, on the fitted
#' design (persons, times and covariates kept): the model of
#' R/growth-integrated.R, whose likelihood integrates `b` out.
#' @param object A `latents_growth_integrated` fit (not a two-part one).
#' @return One value per fitted row, in the fitted order: a number, or for
#'   an ordinal outcome its category as `.ordinal_categories()` gives it.
#' @noRd
.gi_draw <- function(object) {
  spec <- object$spec
  params <- object$params
  n_persons <- spec$n_groups
  classes <- .latents_draw_rows(exp(.mixture_log_softmax(spec$w, params$gamma)))
  factors <- .gi_factors(spec, params)
  standard <- matrix(stats::rnorm(n_persons * spec$n_random), n_persons, spec$n_random)
  effects <- standard
  invisible(lapply(seq_len(spec$n_classes), function(k) {
    members <- which(classes == k)
    effects[members, ] <<- standard[members, , drop = FALSE] %*% t(factors[[k]])
  }))
  person <- spec$group_index
  row_class <- classes[person]
  at <- cbind(seq_len(spec$n), row_class)
  fixed <- .mixture_linear_predictors(spec, params)
  eta <- fixed[at] + rowSums(spec$random_design * effects[person, , drop = FALSE])
  # A variance (censored normal) or dispersion (negative binomial), and the
  # probability of a structural zero, of each row in its own class.
  dispersion <- function() .gi_dispersion(spec, params, fixed)[at]
  count_state <- function() {
    stats::rbinom(spec$n, 1L, 1 - stats::plogis(.gi_inflation_logits(spec, params, fixed))[at])
  }
  switch(spec$family,
    binomial = stats::rbinom(spec$n, spec$trials,
                             .mixture_inverse_link(eta, .mixture_link(spec))),
    poisson = stats::rpois(spec$n, exp(eta)),
    negative_binomial = stats::rnbinom(spec$n, size = 1 / dispersion(), mu = exp(eta)),
    zero_inflated_poisson = stats::rpois(spec$n, exp(eta)) * count_state(),
    zero_inflated_negative_binomial = stats::rnbinom(
      spec$n, size = 1 / dispersion(), mu = exp(eta)) * count_state(),
    censored_normal = pmin(pmax(stats::rnorm(spec$n, eta, sqrt(dispersion())),
                                spec$bounds[["lower"]]), spec$bounds[["upper"]]),
    ordinal = {
      probabilities <- Reduce(`+`, lapply(seq_len(spec$n_classes), function(k) {
        .ordinal_probabilities(eta, params$thresholds[, k], .mixture_link(spec)) *
          (row_class == k)
      }))
      .ordinal_categories(spec, .latents_draw_rows(probabilities))
    })
}

#' @noRd
#' @export
simulate.latents_growth_integrated <- function(object, nsim = 1, seed = NULL, ...) {
  .latents_require("`nsim` must be a single positive integer" = .mixture_is_count(nsim))
  .multilpa_check_seed(seed)
  .mixture_with_seed(seed, {
    draws <- lapply(seq_len(nsim), function(i) .gi_draw(object))
    stats::setNames(as.data.frame(draws), paste0("sim_", seq_len(nsim)))
  })
}

#' @noRd
#' @export
simulate.latents_occasion_profiles <- simulate.multilpa_ct_lta
