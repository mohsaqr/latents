# Score tests and expected parameter changes for the omitted direct effects
# of named covariates on the indicators: score_tests(x, covariates = ).
#
# The fitted model leaves every indicator independent of the covariate given
# the class (or the state of a latent transition model). A row frees the
# direct effect of one covariate on one indicator: in one class alone
# (`"profile_k"`, Mplus's modification index of `y ON x` in a class), the
# same in every class (`"shared"`, uniform differential item functioning,
# Latent GOLD's `y <- x`) or a separate one in every class, tested jointly
# (`"varying"`, non-uniform differential item functioning, Latent GOLD's
# `y <- x | Class`). The statistic and the expected parameter change are
# those of R/score-tests.R, from the observed information of the extended
# model at the restricted estimates; no model is refitted.
#
# The log likelihood is written here independently of the estimation
# engines, in two parts: the log density of every row in every class given
# the measurement parameters (and the omitted effect), and the class
# structure that mixes them (class shares, a multinomial regression of the
# classes on the membership covariates, or a first-order Markov chain over
# the occasions of a latent transition model).

#' Score tests of the direct effects of named covariates
#'
#' @param x The fit.
#' @param covariates Names of columns of the fit's data, or a data frame or
#'   matrix with one row per row of the fitting data.
#' @param adjust A [stats::p.adjust()] method, already matched.
#' @param alpha The level a row is flagged at, on the adjusted p-value.
#' @return A `latents_table`, one row per covariate, indicator and scope.
#' @noRd
.latents_covariate_scores <- function(x, covariates, adjust, alpha) {
  model <- .latents_covariate_model(x, covariates)
  restricted <- function(t) model$log_likelihood(t, NULL)
  maximum <- .latents_covariate_maximum(restricted, model$theta, model$steps)
  model$theta <- maximum$theta
  inverse <- maximum$inverse
  rows <- lapply(model$cells, function(cell) {
    score <- .latents_dif_cell(model, cell, inverse)
    data.frame(class = cell$label, covariate = cell$covariate, indicator = cell$indicator,
               df = cell$size, statistic = score$statistic,
               p_value = stats::pchisq(score$statistic, df = cell$size, lower.tail = FALSE),
               epc = score$epc, epc_z = score$epc_z, stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows)
  unidentified <- is.na(table$statistic)
  if (any(unidentified)) {
    warning(warningCondition(sprintf(paste(
      "The observed information of the freed effect is not positive definite at",
      "the fitted estimates for %d row%s (%s): the effect is not identified there,",
      "or too strong for the score approximation; their statistic is NA."),
      sum(unidentified),
      if (sum(unidentified) == 1L) "" else "s",
      toString(sprintf("%s %s ~ %s", table$class[unidentified], table$indicator[unidentified],
                       table$covariate[unidentified]))),
      class = "latents_unidentified_dependence", call = NULL))
  }
  table$p_adjusted <- stats::p.adjust(table$p_value, method = adjust)
  table$flagged <- !is.na(table$p_adjusted) & table$p_adjusted < alpha
  table <- table[c("class", "covariate", "indicator", "df", "statistic", "p_value",
                   "p_adjusted", "epc", "epc_z", "flagged")]
  .latents_table(table, title = sprintf(paste(
    "Score tests for omitted direct effects of covariates on indicators",
    "(p adjusted by %s, flagged below %s)"), adjust, format(alpha)))
}

#' The maximum of the restricted likelihood, and its inverse information
#'
#' EM stops a little short of the maximum (by about 1e-5 in an estimate where
#' the classes overlap), and the score of an omitted effect is of first order
#' in that distance. Newton steps with the observed information put the free
#' parameters on the maximum, so the tests do not depend on where the fit
#' stopped; a fit already there is left as it is.
#' @param restricted The log likelihood of the fitted model, of its free
#'   coordinates.
#' @param theta The fitted estimates.
#' @param steps The probe of each coordinate (1e-4 of its natural scale).
#' @return A list: `theta` and `inverse`, the inverse of the observed
#'   information there. Raises `latents_singular_information`.
#' @noRd
.latents_covariate_maximum <- function(restricted, theta, steps) {
  p <- length(theta)
  inverse_at <- function(t) {
    information <- -.latents_gradient_jacobian(restricted, t, seq_len(p), steps)
    information <- (information + t(information)) / 2
    if (inherits(tryCatch(chol(information), error = identity), "error")) {
      stop(errorCondition(paste(
        "The observed information of the fitted parameters is not positive",
        "definite, so the score tests cannot be computed."),
        class = "latents_singular_information", call = NULL))
    }
    chol2inv(chol(information))
  }
  # A step below 1e-8 of a coordinate's scale changes no reported digit. At
  # most three steps: the first removes what EM left, and Newton's method
  # converges quadratically from there.
  Reduce(function(state, iteration) {
    if (state$done) return(state)
    move <- drop(state$inverse %*% .latents_complex_gradient(restricted, state$theta))
    if (!all(is.finite(move)) || max(abs(move) / (1e4 * steps)) < 1e-8) {
      return(c(state[c("theta", "inverse")], list(done = TRUE)))
    }
    moved <- state$theta + move
    # A step that lowers the log likelihood is not taken: the tests are then
    # those at the fitted estimates.
    if (!isTRUE(restricted(moved) >= restricted(state$theta))) {
      return(c(state[c("theta", "inverse")], list(done = TRUE)))
    }
    list(theta = moved, inverse = inverse_at(moved), done = FALSE)
  }, seq_len(3L), list(theta = theta, inverse = inverse_at(theta), done = FALSE))
}

#' The extended log likelihood of a fit for the direct effects of covariates
#'
#' @param x The fit.
#' @param covariates The `covariates` argument of score_tests().
#' @return A list: `theta` (structural, then measurement coordinates),
#'   `log_likelihood(theta, omitted)` with `omitted` `NULL` or
#'   `list(cell =, value =)`, `steps` and `cells` (each with `label`,
#'   `classes`, `varying`, `covariate`, `indicator`, `index`, `column`,
#'   `size` and `unit`). Raises `latents_unsupported_fit_statistic` for a fit
#'   outside the tests and `latents_bad_argument` for covariates that cannot
#'   be used.
#' @noRd
.latents_covariate_model <- function(x, covariates) {
  if (!inherits(x, .latents_model_classes) && !inherits(x, "multilpa_known_class")) {
    stop(errorCondition(sprintf(
      "score_tests() takes a fitted profile or class model, but `x` is %s.",
      .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  refuse <- function(reason) {
    stop(errorCondition(sprintf("score_tests() is not available for this fit: %s", reason),
                        class = "latents_unsupported_fit_statistic", call = NULL))
  }
  general <- inherits(x, "multilpa_lta")
  chain <- general || inherits(x, "multilpa_transitions")
  if (!inherits(x, c("multilpa", "multilpa_covariates", "multilpa_transitions",
                     "multilpa_lta")) ||
      inherits(x, c("multilpa_additive", "multilpa_cross_level"))) {
    refuse("with `covariates` it takes a model from lpa(), lca() or lta().")
  }
  if (general) {
    if (!identical(as.integer(x$order %||% 1L), 1L) || isTRUE(x$mover_stayer) ||
        isTRUE(x$perfect) || !is.list(x$measurement) || length(x$measurement) != 1L) {
      refuse(paste("a latent transition model needs first-order transitions, measurement",
                   "equal over the occasions (`measurement = \"invariant\"`) and no",
                   "mover-stayer classes."))
    }
    # The measurement block of the general engine, under the names of the
    # other fits; its continuous indicators are stored centred.
    block <- x$measurement[[1L]]
    x$means <- block$means
    x$variances <- block$variances
    x$response_probabilities <- block$response_probabilities
    x$indicator_data <- if (ncol(x$x) > 0L) sweep(x$x, 2L, x$centers, "+") else x$x
    x$categorical_data <- x$codes
  }
  if (x$n_group_classes > 1L || length(x$group_covariates) > 0L ||
      !identical(x$profile_slopes %||% "shared", "shared")) {
    refuse("it takes a model with one group class.")
  }
  if (!chain && !(isTRUE(x$single_level) ||
                  identical(as.integer(x$n_groups), as.integer(x$n_observations)))) {
    refuse("it takes a single-level model.")
  }
  if (.latents_is_weighted(x)) refuse("sampling weights are not supported.")
  if (.latents_has_design(x)) {
    refuse(paste("`strata` and `fpc` define a design-based variance, and the score",
                 "statistic's chi-square reference is model-based."))
  }
  if (isTRUE(x$noise)) refuse("a noise component is not supported.")
  if (.latents_posterior_mode(x$prior)) {
    refuse("a fit with `prior` is not at a maximum of the likelihood.")
  }
  if (!is.null(x$local_dependence) || !is.null(x$covariance_pattern)) {
    refuse("local dependencies are not supported with `covariates`.")
  }
  if (length(.latents_fit_direct_argument(x$extra_data)) > 0L ||
      length(x$arguments$direct_effects) > 0L ||
      length(x$fixed %||% character()) > 0L || .latents_has_constraints(x)) {
    refuse("direct effects, fixed parameters and constraints are not supported.")
  }
  if (!isTRUE(x$converged)) refuse("the fit did not converge.")
  if (.latents_boundary_active(x)) {
    refuse(paste("a parameter is on its bound (a variance, a response probability or a",
                 "transition probability at its floor)."))
  }
  continuous <- .multilpa_continuous_names(x)
  categorical <- x$categorical %||% character()
  others <- setdiff(x$vars, c(continuous, categorical))
  if (length(others) > 0L || (length(continuous) > 0L && length(categorical) > 0L)) {
    refuse("every indicator must be continuous, or every indicator categorical.")
  }
  n_classes <- as.integer(x$n_profiles)
  measurement <- if (length(continuous) > 0L) {
    equal <- if (chain) {
      if (!identical(x$covariance_model %||% "diagonal", "diagonal")) {
        refuse("a transition model of continuous indicators needs `covariance_model = \"diagonal\"`.")
      }
      identical(x$variance_model, "equal")
    } else {
      structure <- x$covariance_structure %||% ""
      if (!structure %in% c("EEI", "VVI")) {
        refuse("a profile model needs the diagonal structure \"EEI\" or \"VVI\".")
      }
      identical(structure, "EEI")
    }
    y <- x$indicator_data[, x$vars, drop = FALSE]
    if (anyNA(y)) refuse("missing indicator values are not supported.")
    # The variances of a fit with covariates carry no names: their columns
    # are those of the means. One row per class, or a single row shared by
    # the classes.
    variances <- if (identical(dim(x$variances), dim(x$means))) x$variances else
      if (length(x$variances) == ncol(x$means)) {
        matrix(as.vector(x$variances), nrow(x$means), ncol(x$means), byrow = TRUE)
      } else refuse("its variances are not one per class and indicator.")
    columns <- match(x$vars, colnames(x$means))
    .latents_covariate_gaussian(y, x$means[, columns, drop = FALSE],
                                variances[, columns, drop = FALSE], equal)
  } else {
    codes <- x$categorical_data[, x$vars, drop = FALSE]
    if (anyNA(codes)) refuse("missing indicator values are not supported.")
    .latents_covariate_categorical(codes, x$response_probabilities[x$vars], n_classes)
  }
  structure <- if (general) .latents_covariate_moves(x, refuse) else
    if (chain) .latents_covariate_chain(x, refuse) else .latents_covariate_shares(x, refuse)
  n_structure <- length(structure$theta)
  theta <- c(structure$theta, measurement$theta)
  log_likelihood <- function(t, omitted) {
    structure$mix(t[seq_len(n_structure)],
                  measurement$log_density(t[-seq_len(n_structure)], omitted))
  }
  # The independent likelihood must be the fitted one, at the fitted point
  # (to the precision EM stopped at; a term the tests do not model moves it
  # by far more).
  reproduced <- log_likelihood(theta, NULL)
  if (!isTRUE(all.equal(reproduced, x$log_likelihood, tolerance = 1e-6))) {
    refuse(sprintf(paste(
      "its log likelihood (%s) is not reproduced from its estimates (%s), so it",
      "holds a term the tests do not model."),
      format(x$log_likelihood, digits = 12), format(reproduced, digits = 12)))
  }
  tested <- .latents_score_covariates(x, covariates)
  spread <- apply(tested, 2L, stats::sd)
  scopes <- c(lapply(seq_len(n_classes), function(k) {
    list(label = sprintf("profile_%d", k), classes = k, varying = FALSE)
  }), if (n_classes > 1L) list(
    list(label = "shared", classes = seq_len(n_classes), varying = FALSE),
    list(label = "varying", classes = seq_len(n_classes), varying = TRUE)))
  vars <- x$vars
  cells <- unlist(lapply(seq_len(ncol(tested)), function(column) {
    unlist(lapply(seq_along(vars), function(index) {
      lapply(scopes, function(scope) {
        c(scope, list(
          covariate = colnames(tested)[[column]], indicator = vars[[index]],
          index = index, column = column, values = tested[, column],
          block = measurement$sizes[[index]],
          scaled = !scope$varying && length(scope$classes) == 1L,
          size = measurement$sizes[[index]] * if (scope$varying) n_classes else 1L,
          # A shift of one (pooled) standard deviation of the indicator, or
          # of one logit, per standard deviation of the covariate is the
          # unit the freed effect enters in.
          unit = measurement$scales[[index]] / spread[[column]]))
      })
    }), recursive = FALSE)
  }), recursive = FALSE)
  list(theta = theta, log_likelihood = log_likelihood,
       steps = c(structure$steps, measurement$steps), cells = cells)
}

#' The covariates to test, one numeric column each
#'
#' @param x The fit.
#' @param covariates Column names of the fit's data, or a data frame or
#'   matrix aligned with its rows.
#' @return A numeric matrix with column names, one row per row of the
#'   fitting data. Raises `latents_bad_argument`.
#' @noRd
.latents_score_covariates <- function(x, covariates) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  n <- as.integer(x$n_observations)
  frame <- if (is.character(covariates)) {
    if (length(covariates) == 0L || anyNA(covariates) || anyDuplicated(covariates) > 0L) {
      bad("`covariates` must name one or more different columns.")
    }
    source <- if (is.data.frame(x$data) && nrow(x$data) == n) x$data else
      .multilpa_membership_covariate_frame(x)
    missing_names <- setdiff(covariates, names(source))
    if (length(missing_names) > 0L) {
      bad(sprintf(paste(
        "`covariates`: %s %s not in the data of the fit; give a data frame with one",
        "row per row of the fitting data instead."), toString(missing_names),
        if (length(missing_names) == 1L) "is" else "are"))
    }
    source[covariates]
  } else if (is.data.frame(covariates)) {
    covariates
  } else if (is.matrix(covariates) && !is.null(colnames(covariates))) {
    as.data.frame(covariates)
  } else {
    bad(paste("`covariates` must be column names of the fit's data, or a data frame",
              "(or a matrix with column names) of the covariates."))
  }
  if (ncol(frame) == 0L || nrow(frame) != n) {
    bad(sprintf("`covariates` must have one row per row of the fitting data (%d), and a column.", n))
  }
  if (anyDuplicated(names(frame)) > 0L || any(names(frame) %in% x$vars)) {
    bad("`covariates` must have different names, none of them an indicator of the model.")
  }
  usable <- vapply(frame, function(column) {
    (is.numeric(column) || is.logical(column)) && !anyNA(column) && all(is.finite(column)) &&
      stats::sd(as.numeric(column)) > 0
  }, logical(1))
  if (!all(usable)) {
    bad(sprintf(paste(
      "`covariates`: %s must be numeric, without missing values, and not constant",
      "(code a factor as indicator columns)."), toString(names(frame)[!usable])))
  }
  matrix(as.numeric(unlist(frame, use.names = FALSE)), n, ncol(frame),
         dimnames = list(NULL, names(frame)))
}

#' The class shares of a profile or class model, with or without covariates
#'
#' @param x The fit.
#' @param refuse The refusal of `.latents_covariate_model()`.
#' @return A list: `theta` (the class logits, or the membership coefficients
#'   of every class but the last), `steps` and `mix(theta, log_density)`,
#'   the log likelihood from the rows by classes log densities.
#' @noRd
.latents_covariate_shares <- function(x, refuse) {
  n_classes <- as.integer(x$n_profiles)
  if (inherits(x, "multilpa_covariates")) {
    design <- as.matrix(.multilpa_membership_covariate_frame(x))
    if (ncol(design) != length(x$profile_covariates) || anyNA(design)) {
      refuse("the fit does not carry its covariates.")
    }
    coefficients <- x$profile_coefficients
    if (!is.matrix(coefficients) ||
        !identical(dim(coefficients), c(ncol(design) + 1L, n_classes - 1L))) {
      refuse("its membership coefficients are not one column per class but the last.")
    }
    membership <- list(design = cbind(1, design), n_classes = n_classes)
    theta <- as.vector(coefficients)
    steps <- 1e-4 * rep(c(1, 1 / apply(design, 2L, stats::sd)), times = n_classes - 1L)
  } else {
    shares <- drop(x$profile_probabilities)
    membership <- list(design = matrix(1, as.integer(x$n_observations), 1L),
                       n_classes = n_classes)
    theta <- log(shares[-n_classes] / shares[n_classes])
    steps <- rep(1e-4, n_classes - 1L)
  }
  mix <- function(t, log_density) {
    sum(.latents_row_log_sum(.latents_dif_log_shares(t, membership) + log_density))
  }
  list(theta = theta, steps = steps, mix = mix)
}

#' The Markov chain of a latent transition model with homogeneous transitions
#'
#' The coordinates are the logits of the initial state probabilities and of
#' every row of the transition matrix, each against the last state. The log
#' likelihood of a person is the forward recursion over the occasions.
#' @param x The fit of `lta()`.
#' @param refuse The refusal of `.latents_covariate_model()`.
#' @return A list as `.latents_covariate_shares()`.
#' @noRd
.latents_covariate_chain <- function(x, refuse) {
  n_states <- as.integer(x$n_profiles)
  n_occasions <- as.integer(x$n_occasions)
  person <- as.integer(x$group_index)
  n_persons <- as.integer(x$n_groups)
  if (n_states < 2L || n_occasions < 2L) refuse("it needs two or more states and occasions.")
  occasion <- match(x$time_values, sort(unique(x$time_values)))
  # One row for every person at every occasion: `slot` holds its position.
  slot <- matrix(NA_integer_, n_persons, n_occasions)
  slot[cbind(person, occasion)] <- seq_along(person)
  if (!isTRUE(x$balanced) || length(person) != n_persons * n_occasions || anyNA(slot)) {
    refuse("every person must be observed at every occasion.")
  }
  initial <- drop(x$initial_probabilities)
  transition <- matrix(x$transition_probabilities, n_states, n_states)
  if (any(x$empty_transition_rows) || any(c(initial, transition) <= 0)) {
    refuse("an initial or transition probability is zero or was not estimated.")
  }
  theta <- c(log(initial[-n_states] / initial[n_states]),
             as.vector(t(log(transition[, -n_states, drop = FALSE] / transition[, n_states]))))
  mix <- function(t, log_density) {
    start <- c(t[seq_len(n_states - 1L)], 0)
    start <- start - .latents_log_sum(start)
    move <- cbind(matrix(t[n_states - 1L + seq_len(n_states * (n_states - 1L))], n_states,
                         n_states - 1L, byrow = TRUE), 0)
    move <- move - .latents_row_log_sum(move)
    first <- matrix(start, n_persons, n_states, byrow = TRUE) +
      log_density[slot[, 1L], , drop = FALSE]
    # The forward recursion over the occasions: the state of each depends on
    # the one before.
    last <- Reduce(function(forward, s) {
      vapply(seq_len(n_states), function(k) {
        .latents_row_log_sum(forward + matrix(move[, k], n_persons, n_states, byrow = TRUE))
      }, vector(mode(t), n_persons)) + log_density[slot[, s], , drop = FALSE]
    }, seq_len(n_occasions)[-1L], first)
    sum(.latents_row_log_sum(last))
  }
  list(theta = theta, steps = rep(1e-4, length(theta)), mix = mix)
}

#' The Markov chain of a latent transition model with regressions
#'
#' The model of the general engine of `lta()`: the initial states regressed
#' on the initial design (the last state the reference) and, at every
#' occasion after the first, the move out of each state regressed on that
#' occasion's design (staying the reference). The designs hold the
#' intercepts (one, or one per occasion with `transitions = "occasion"`) and
#' the covariates of the model.
#' @param x The fit of `lta()`, of class `multilpa_lta`.
#' @param refuse The refusal of `.latents_covariate_model()`.
#' @return A list as `.latents_covariate_shares()`.
#' @noRd
.latents_covariate_moves <- function(x, refuse) {
  n_states <- as.integer(x$n_profiles)
  n_occasions <- as.integer(x$layout$n_occasions)
  slot <- x$layout$slot
  n_persons <- nrow(slot)
  if (n_states < 2L || n_occasions < 2L) refuse("it needs two or more states and occasions.")
  if (anyNA(slot) || !all(x$layout$span == n_occasions) ||
      length(unique(as.vector(slot))) != as.integer(x$n_observations)) {
    refuse("every person must be observed at every occasion.")
  }
  start_design <- x$designs$initial
  move_designs <- x$designs$transition
  n_start <- ncol(start_design)
  n_move <- ncol(move_designs[[1L]])
  start_coefficients <- x$initial_coefficients
  move_coefficients <- x$transition_coefficients
  if (!identical(dim(start_coefficients), c(n_start, n_states - 1L, 1L)) ||
      !identical(dim(move_coefficients), c(n_move, n_states - 1L, n_states, 1L)) ||
      length(move_designs) != n_occasions - 1L) {
    refuse("its initial and transition coefficients are not those of one group class.")
  }
  theta <- c(as.vector(start_coefficients), as.vector(move_coefficients))
  n_start_theta <- n_start * (n_states - 1L)
  # A covariate column is probed on its own scale; an intercept by 1e-4.
  spread <- function(design) {
    deviation <- apply(design, 2L, stats::sd)
    ifelse(deviation > 0, deviation, 1)
  }
  steps <- 1e-4 / c(rep(spread(start_design), times = n_states - 1L),
                    rep(spread(do.call(rbind, move_designs)),
                        times = (n_states - 1L) * n_states))
  mix <- function(t, log_density) {
    eta <- cbind(start_design %*% matrix(t[seq_len(n_start_theta)], n_start), 0)
    first <- eta - .latents_row_log_sum(eta) + log_density[slot[, 1L], , drop = FALSE]
    coefficients <- array(t[-seq_len(n_start_theta)], c(n_move, n_states - 1L, n_states))
    last <- Reduce(function(forward, s) {
      design <- move_designs[[s - 1L]]
      # From every state: the log probability of each destination, staying
      # the reference of the regression.
      moves <- lapply(seq_len(n_states), function(origin) {
        others <- setdiff(seq_len(n_states), origin)
        eta <- cbind(design %*% matrix(coefficients[, , origin], n_move), 0)
        (eta - .latents_row_log_sum(eta))[, order(c(others, origin)), drop = FALSE]
      })
      vapply(seq_len(n_states), function(k) {
        .latents_row_log_sum(vapply(seq_len(n_states), function(origin) {
          forward[, origin] + moves[[origin]][, k]
        }, vector(mode(t), n_persons)))
      }, vector(mode(t), n_persons)) + log_density[slot[, s], , drop = FALSE]
    }, seq_len(n_occasions)[-1L], first)
    sum(.latents_row_log_sum(last))
  }
  list(theta = theta, steps = steps, mix = mix)
}

#' The log density of diagonal Gaussian indicators, with an omitted effect
#'
#' The coordinates are the means and the log variances (one per class and
#' indicator, or one per indicator when equal across classes). An omitted
#' cell shifts its indicator by `value * unit * covariate` in its classes,
#' by a separate value in each when it varies.
#'
#' With the observed information a score statistic depends on the chart of
#' the omitted parameter when its score is not zero. An effect common to the
#' classes, and the class-varying set, are the regression slopes themselves,
#' as Latent GOLD tests `y <- x` and `y <- x | Class`. An effect in one class
#' alone (`cell$scaled`) is the slope over that class's residual variance,
#' `b / variance`, the natural parameter of the normal density: the chart
#' that reproduces Mplus's modification index of `y ON x` in a class (as the
#' precision element reproduces its index of `WITH`, R/score-tests.R). The
#' gradient and the reported change are those of the slope either way.
#' @param y Rows by indicators.
#' @param means,variances Classes by indicators.
#' @param equal Whether the variances are equal across classes.
#' @return A list: `theta`, `steps`, `sizes` (parameters of one effect on
#'   each indicator), `scales` and `log_density(theta, omitted)`, rows by
#'   classes.
#' @noRd
.latents_covariate_gaussian <- function(y, means, variances, equal) {
  n_classes <- nrow(means)
  n_vars <- ncol(means)
  rows <- nrow(y)
  log_variances <- if (equal) log(variances[1L, ]) else log(as.vector(t(variances)))
  log_density <- function(t, omitted) {
    mean <- matrix(t[seq_len(n_classes * n_vars)], n_classes, n_vars, byrow = TRUE)
    variance <- matrix(exp(t[n_classes * n_vars + seq_along(log_variances)]),
                       n_classes, n_vars, byrow = TRUE)
    vapply(seq_len(n_classes), function(k) {
      residual <- sweep(y, 2L, mean[k, ], "-")
      if (!is.null(omitted) && k %in% omitted$cell$classes) {
        cell <- omitted$cell
        effect <- omitted$value[[if (cell$varying) match(k, cell$classes) else 1L]] * cell$unit
        # The effect in one class alone enters over the class's residual
        # variance (see the chart above): the factor is 1 at the fit.
        if (cell$scaled) effect <- effect * variance[k, cell$index] / variances[k, cell$index]
        residual[, cell$index] <- residual[, cell$index] - effect * cell$values
      }
      -0.5 * rowSums(log(2 * pi * matrix(variance[k, ], rows, n_vars, byrow = TRUE)) +
                       sweep(residual^2, 2L, variance[k, ], "/"))
    }, vector(mode(t), rows))
  }
  list(theta = c(as.vector(t(means)), log_variances), log_density = log_density,
       steps = c(1e-4 * sqrt(as.vector(t(variances))), rep(1e-4, length(log_variances))),
       sizes = rep(1L, n_vars), scales = sqrt(colMeans(variances)))
}

#' The log density of categorical indicators, with an omitted effect
#'
#' The coordinates are, per item and class, the log odds of each category
#' against the first. An omitted cell adds `value_c * unit * covariate` to
#' each of its item's baseline-category logits in its classes, by a separate
#' set of values in each when it varies.
#' @param codes Rows by items, category codes from 1.
#' @param probabilities One classes by categories matrix per item.
#' @param n_classes Number of classes.
#' @return A list as `.latents_covariate_gaussian()`.
#' @noRd
.latents_covariate_categorical <- function(codes, probabilities, n_classes) {
  n_categories <- vapply(probabilities, ncol, integer(1))
  item_logits <- lapply(probabilities, function(p) log(p[, -1L, drop = FALSE] / p[, 1L]))
  sizes <- vapply(item_logits, length, integer(1))
  ends <- cumsum(c(0L, sizes))
  rows <- nrow(codes)
  log_density <- function(t, omitted) {
    logits <- lapply(seq_along(sizes), function(j) {
      cbind(0, matrix(t[ends[j] + seq_len(sizes[j])], n_classes, n_categories[j] - 1L,
                      byrow = TRUE))
    })
    vapply(seq_len(n_classes), function(k) {
      terms <- vapply(seq_along(logits), function(j) {
        if (!is.null(omitted) && j == omitted$cell$index && k %in% omitted$cell$classes) {
          cell <- omitted$cell
          at <- if (cell$varying) (match(k, cell$classes) - 1L) * cell$block else 0L
          effect <- omitted$value[at + seq_len(cell$block)] * cell$unit
          linear <- outer(cell$values, c(0, effect)) +
            matrix(logits[[j]][k, ], rows, n_categories[j], byrow = TRUE)
          linear[cbind(seq_len(rows), codes[, j])] - .latents_row_log_sum(linear)
        } else {
          (logits[[j]][k, ] - .latents_log_sum(logits[[j]][k, ]))[codes[, j]]
        }
      }, vector(mode(t), rows))
      rowSums(matrix(terms, nrow = rows))
    }, vector(mode(t), rows))
  }
  list(theta = unlist(lapply(item_logits, \(l) as.vector(t(l))), use.names = FALSE),
       log_density = log_density, steps = rep(1e-4, sum(sizes)),
       sizes = unname(n_categories - 1L), scales = rep(1, length(sizes)))
}
