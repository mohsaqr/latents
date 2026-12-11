# simulate() for the profile, class and transition models.
#
# One draw of a fitted model is the fitted design (its units, occasions and
# covariates, on which the model conditions) with every indicator drawn
# afresh from the fitted parameters, and the classes the draw went through.
# The draws are the ones the parametric bootstrap uses (R/simulation-service.R
# and the engines' own simulators): the bootstrap's statistics and simulate()
# read one generator. What is added here is what a caller of simulate() needs
# and the bootstrap does not: the true classes, every value drawn (a FIML
# fit's missing cells are not carried over), several draws in one tidy table,
# and draws of another sample size.

#' The kind of draw a fitted model takes
#'
#' @param object A fitted model.
#' @return One string: `"known"`, `"random_intercept"`, `"transition"`,
#'   `"additive"`, `"covariates"`, `"cross_level"` or `"profile"`.
#' @noRd
.latents_simulate_kind <- function(object) {
  if (inherits(object, "multilpa_known_class")) return("known")
  if (inherits(object, "multilpa_ri_lta")) return("random_intercept")
  if (inherits(object, c("multilpa_transitions", "multilpa_lta"))) return("transition")
  if (inherits(object, "multilpa_additive")) return("additive")
  if (inherits(object, "multilpa_covariates")) return("covariates")
  if (inherits(object, "multilpa_cross_level")) return("cross_level")
  "profile"
}

#' Refuse a model simulate() cannot draw from
#'
#' A cross-level fit maximizes a working likelihood that scores the ratings
#' and the group means computed from those same ratings as if they were
#' separate observations: it is not the distribution of any data, so there is
#' nothing to draw from. A fit with a noise component has a uniform class over
#' a region the fit does not record.
#' @param object A fitted model.
#' @return `NULL`, invisibly; raises `latents_unsupported_simulation`.
#' @noRd
.latents_simulate_refuse <- function(object) {
  reason <- if (inherits(object, "multilpa_cross_level")) {
    paste("a cross-level family maximizes a working likelihood of the ratings",
          "and of the group means computed from them, which is not the",
          "distribution of any data. Simulate from the profile model",
          "(multilpa() without `family`) instead")
  } else if (isTRUE(object$noise)) {
    paste("a noise component is uniform over a region the fit does not",
          "record. Refit without `noise` to simulate")
  }
  if (is.null(reason)) return(invisible(NULL))
  stop(errorCondition(sprintf("simulate() cannot draw from this fit: %s.", reason),
                      class = "latents_unsupported_simulation", call = NULL))
}

#' The fitted data a draw replaces the indicators of
#'
#' The data the fit stores, when they are the fitted rows; otherwise the
#' frame the fit's own indicators rebuild.
#' @param object A fitted model.
#' @return A data frame, one row per fitted row.
#' @noRd
.latents_simulate_design <- function(object) {
  stored <- .latents_fit_data(object)
  rows <- object$n_observations %||% object$n_obs
  if (!is.null(stored) && identical(nrow(stored), as.integer(rows))) return(stored)
  if (inherits(object, "multilpa_covariates")) return(.multilpa_cov_stored_data(object))
  if (inherits(object, "multilpa")) return(.multilpa_model_frame(object))
  stop(errorCondition(paste(
    "This fit does not store the data it was fitted to, so its design (units,",
    "occasions and covariates) cannot be rebuilt to simulate on. Refit it with",
    "the current version of latents."),
    class = "latents_incomplete_fit", call = NULL))
}

#' One draw from a fitted model
#'
#' @param object A fitted model.
#' @param design The fitted data, from `.latents_simulate_design()`.
#' @return A list with `data` (the design with its indicators drawn),
#'   `class` (each row's class) and `group_class` (each row's group class,
#'   `NULL` when the model has one).
#' @noRd
.latents_simulate_once <- function(object, design) {
  kind <- .latents_simulate_kind(object)
  drawn <- switch(kind,
    known = .latents_known_simulate(object, design),
    random_intercept = .lta_ri_simulate(object, design),
    transition = .lta_simulate_truth(object, design, carry_missing = FALSE),
    additive = .additive_simulate_truth(object),
    covariates = .multilpa_cov_simulate_truth(object, design),
    profile = .multilpa_simulate_truth(object))
  data <- design
  # Joined items are split back into the caller's columns.
  values <- drawn$data
  if (!is.null(object$local_dependence)) {
    values <- .latents_split_simulated_pairs(values, object$local_dependence)
  }
  replaced <- intersect(setdiff(names(values), c(object$id, object$time)), names(data))
  replaced <- intersect(replaced, .latents_simulate_indicators(object))
  data[replaced] <- lapply(replaced, function(name) {
    .latents_simulated_column(values[[name]], data[[name]])
  })
  n_group_classes <- object$n_group_classes %||% length(object$group_probabilities)
  group_class <- if (identical(kind, "additive") ||
                     (!identical(kind, "known") && isTRUE(n_group_classes > 1L))) {
    as.integer(drawn$group_class)
  }
  list(data = data,
       class = if (!identical(kind, "additive")) as.integer(drawn$profile),
       group_class = group_class)
}

#' The indicator columns of a fit, as the caller's data name them
#' @param object A fitted model.
#' @return A character vector.
#' @noRd
.latents_simulate_indicators <- function(object) {
  vars <- object$vars
  pairs <- object$local_dependence
  if (is.null(pairs) || is.null(pairs$name)) return(vars)
  joined <- match(vars, pairs$name)
  unique(c(vars[is.na(joined)], unlist(lapply(which(!is.na(joined)), function(i) {
    c(pairs$item_1[joined[i]], pairs$item_2[joined[i]])
  }))))
}

#' A drawn column in the type of the data's column
#'
#' Categorical draws come back in the stored values' type; a draw of an
#' ordinal indicator is a factor of its labels, put back into the data's type.
#' A column the caller stored as text stays text.
#' @param drawn The drawn values.
#' @param column The data's column.
#' @return The drawn values, typed as `column`.
#' @noRd
.latents_simulated_column <- function(drawn, column) {
  drawn <- .latents_as_column_type(drawn, column)
  if (is.character(column)) return(as.character(drawn))
  # A joined item's draw is split into text labels of its two items.
  if (is.character(drawn) && is.numeric(column)) drawn <- as.numeric(drawn)
  if (is.character(drawn) && is.logical(column)) drawn <- as.logical(drawn)
  if (is.factor(column) && !is.factor(drawn)) {
    return(factor(as.character(drawn), levels = levels(column),
                  ordered = is.ordered(column)))
  }
  if (is.integer(column) && is.numeric(drawn) &&
      isTRUE(all(drawn == round(drawn), na.rm = TRUE))) {
    return(as.integer(round(drawn)))
  }
  attributes(drawn) <- attributes(drawn)[intersect(names(attributes(drawn)),
                                                   c("levels", "class"))]
  drawn
}

#' Split drawn joined items into the two items each joins
#'
#' A local dependence between two categorical items is fitted as one item
#' whose categories are the pairs of their categories; a draw of that item is
#' a draw of the pair.
#' @param values The drawn data, with the joined columns.
#' @param pairs The fit's `local_dependence` record.
#' @return `values` with each pair's two items in place of its joined column.
#' @noRd
.latents_split_simulated_pairs <- function(values, pairs) {
  joined <- intersect(pairs$name, names(values))
  invisible(lapply(joined, function(name) {
    at <- match(name, pairs$name)
    # A drawn joint category is a complete response "first:second"; the
    # items' own categories hold no colon (the join refuses them).
    parts <- strsplit(as.character(values[[name]]), ":", fixed = TRUE)
    values[[pairs$item_1[at]]] <<- vapply(parts, `[`, character(1), 1L)
    values[[pairs$item_2[at]]] <<- vapply(parts, `[`, character(1), 2L)
  }))
  values
}

#' Draws of `n` units from a fitted model's design
#'
#' A unit is what the model draws independently: a row of a single-level
#' model, a group of a multilevel one, a person of a transition model. Draws
#' of the whole design are stacked until there are at least `n` units, and
#' `n` of them are taken at random. Every design unit then appears at most
#' `ceiling(n / N)` times, each time with its own independent draw, so a
#' larger sample repeats the design's covariates and group sizes rather than
#' inventing new ones; the units are renumbered `1..n`.
#' @param object A fitted model.
#' @param design The fitted data.
#' @param n Number of units, or `NULL` for the design itself.
#' @return As `.latents_simulate_once()`, with `n` units.
#' @noRd
.latents_simulate_units <- function(object, design, n) {
  if (is.null(n)) return(.latents_simulate_once(object, design))
  unit_column <- .latents_simulate_unit_column(object)
  unit <- if (is.null(unit_column)) seq_len(nrow(design)) else
    match(design[[unit_column]], unique(design[[unit_column]]))
  n_units <- max(unit)
  copies <- ceiling(n / n_units)
  draws <- lapply(seq_len(copies), function(copy) .latents_simulate_once(object, design))
  chosen <- sort(sample.int(copies * n_units, n))
  copy_of <- (chosen - 1L) %/% n_units + 1L
  unit_of <- (chosen - 1L) %% n_units + 1L
  pieces <- Map(function(copy, own, number) {
    rows <- which(unit == own)
    list(data = draws[[copy]]$data[rows, , drop = FALSE],
         class = draws[[copy]]$class[rows],
         group_class = draws[[copy]]$group_class[rows],
         number = rep(number, length(rows)))
  }, copy_of, unit_of, seq_along(chosen))
  data <- do.call(rbind, lapply(pieces, `[[`, "data"))
  row.names(data) <- NULL
  if (!is.null(unit_column)) {
    data[[unit_column]] <- unlist(lapply(pieces, `[[`, "number"), use.names = FALSE)
  }
  list(data = data,
       class = unlist(lapply(pieces, `[[`, "class"), use.names = FALSE),
       group_class = unlist(lapply(pieces, `[[`, "group_class"), use.names = FALSE))
}

#' The column naming a fit's independent units, `NULL` when they are rows
#' @param object A fitted model.
#' @return A column name or `NULL`.
#' @noRd
.latents_simulate_unit_column <- function(object) {
  if (inherits(object, "multilpa_known_class")) return(NULL)
  if (isTRUE(object$single_level) || is.null(object$id)) return(NULL)
  if (identical(object$n_groups, object$n_observations) &&
      identical(object$id, ".observation")) return(NULL)
  object$id
}

#' simulate() for every profile, class and transition model
#'
#' @param object A fitted model.
#' @param nsim Number of data sets.
#' @param seed `NULL` or a seed.
#' @param n `NULL` or the number of units of each data set.
#' @return The stacked data sets, as documented in [latents-simulate].
#' @noRd
.latents_simulate <- function(object, nsim, seed, n) {
  .latents_require(
    "`nsim` must be a single positive whole number" = .mixture_is_count(nsim),
    "`n` must be NULL or a single positive whole number" =
      is.null(n) || .mixture_is_count(n))
  .multilpa_check_seed(seed)
  .latents_simulate_refuse(object)
  design <- .latents_simulate_design(object)
  if (is.null(seed)) {
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1L)
    state <- get(".Random.seed", envir = globalenv())
  } else {
    state <- structure(seed, kind = as.list(RNGkind()))
  }
  .latents_local_seed(seed)
  draws <- lapply(seq_len(nsim), function(sim) {
    drawn <- .latents_simulate_units(object, design, n)
    frame <- cbind(data.frame(sim = rep(sim, nrow(drawn$data))), drawn$data)
    if (!is.null(drawn$class)) frame$true_class <- drawn$class
    if (!is.null(drawn$group_class)) frame$true_group_class <- drawn$group_class
    frame
  })
  result <- do.call(rbind, draws)
  row.names(result) <- NULL
  attr(result, "seed") <- state
  result
}

#' Simulate data from a fitted profile, class or transition model
#'
#' `simulate()` draws new data sets from a fitted model: the classes from
#' the fitted class probabilities, then every indicator from its class's
#' fitted distribution. The design the model conditions on is kept as it was
#' fitted: the units and their group sizes, the occasions of a transition
#' model, the covariates of class membership, of transitions and of direct
#' effects, and the known classes of a model with known classes. The classes
#' each row was drawn from are returned beside the data, so a data set can be
#' refitted and its estimated classes compared with the true ones.
#'
#' Every indicator type is drawn from its own distribution: normal (with the
#' fit's covariance structure, chosen covariances and direct effects),
#' nominal and binary, ordinal (adjacent-category or cumulative), count
#' (Poisson, negative binomial and their zero-inflated forms) and censored
#' normal; two items with a local dependence are drawn jointly. A fit with
#' constraints draws from its constrained estimates. A factor mixture from
#' [fmm()] draws from each profile's implied covariance. A random-intercept
#' transition model draws each person's intercept from the standard normal.
#'
#' @param object A fitted model from [lpa()], [lca()], [multilpa()],
#'   [multilca()], [fmm()] or [lta()].
#' @param nsim Number of data sets to draw.
#' @param seed `NULL` (the current random stream) or a whole number for
#'   [set.seed()]. With a seed, the caller's random stream is restored
#'   afterwards.
#' @param n `NULL` (the fitted sample) or the number of units of each data
#'   set: rows of a single-level model, groups of a multilevel one, persons of
#'   a transition model. Units of the fitted design are drawn at random, each
#'   at most `ceiling(n / N)` times and each time with its own draw, and are
#'   renumbered `1..n`.
#' @param ... Not used.
#' @return A data frame with one row per row of each data set, the data sets
#'   stacked:
#'   * `sim`: the data set, `1..nsim`;
#'   * the columns of the fitted data, with every indicator drawn (missing
#'     values of the fitted data are drawn too) and the other columns as
#'     fitted;
#'   * `true_class`: the class (profile, or state of a transition model) the
#'     row was drawn from; absent for a model with group classes only
#'     (`family = "additive"`);
#'   * `true_group_class`: the group class, for a model with more than one.
#'
#'   The attribute `"seed"` records the random state, as [stats::simulate()]
#'   does. Errors: `latents_bad_argument` for `nsim`, `n` or `seed`;
#'   `latents_unsupported_simulation` for a cross-level family and a fit with
#'   a noise component; `latents_incomplete_fit` for a fit that stores no
#'   data.
#' @seealso [monte_carlo()] simulates and refits many data sets;
#'   [bootstrap_lrt()] simulates from a fitted null model.
#' @examples
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' simulated <- simulate(fit, nsim = 2, seed = 1)
#' head(simulated)
#' @name latents-simulate
#' @aliases simulate.multilpa
NULL

#' @rdname latents-simulate
#' @export
simulate.multilpa <- function(object, nsim = 1, seed = NULL, n = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "simulate()",
                                 "It takes `nsim`, `seed` and `n`.")
  .latents_simulate(object, nsim, seed, n)
}

#' @rdname latents-simulate
#' @export
simulate.multilpa_covariates <- simulate.multilpa

#' @rdname latents-simulate
#' @export
simulate.multilpa_transitions <- simulate.multilpa

#' @rdname latents-simulate
#' @export
simulate.multilpa_lta <- simulate.multilpa

#' @rdname latents-simulate
#' @export
simulate.multilpa_ri_lta <- simulate.multilpa

#' @rdname latents-simulate
#' @export
simulate.multilpa_additive <- simulate.multilpa

#' @rdname latents-simulate
#' @export
simulate.multilpa_known_class <- simulate.multilpa

#' @rdname latents-simulate
#' @export
simulate.multilpa_cross_level <- simulate.multilpa

#' Draw from a model with known classes
#'
#' The known classes are observed: each unit keeps its own, and its profile
#' and indicators are drawn from its known class's mixture.
#' @param object A `multilpa_known_class` fit.
#' @param design The fitted data.
#' @return As `.multilpa_simulate_truth()`, the rows in the data's order.
#' @noRd
.latents_known_simulate <- function(object, design) {
  index <- object$known_class$index
  vars <- .latents_simulate_indicators(object)
  data <- design[vars]
  profile <- integer(length(index))
  invisible(lapply(seq_along(object$views), function(class) {
    rows <- which(index == class)
    drawn <- .multilpa_simulate_truth(object$views[[class]])
    values <- drawn$data
    view_pairs <- object$views[[class]]$local_dependence
    if (!is.null(view_pairs)) values <- .latents_split_simulated_pairs(values, view_pairs)
    lapply(vars, function(name) {
      data[[name]][rows] <<- .latents_simulated_column(values[[name]], design[[name]])
    })
    profile[rows] <<- drawn$profile
  }))
  list(data = data, profile = profile, group_class = NULL)
}

#' Draw from a random-intercept transition model
#'
#' Each person's intercept is standard normal; their states follow the
#' fitted chain over the occasions; each indicator is drawn from its family
#' at its state's linear predictor plus the person's loading times intercept.
#' @param object A `multilpa_ri_lta` fit.
#' @param design The fitted data.
#' @return A list with `data` (the indicators), `profile` (each row's state)
#'   and `group_class` (`NULL`).
#' @noRd
.lta_ri_simulate <- function(object, design) {
  spec <- object$spec
  n_profiles <- object$n_profiles
  parameters <- .lta_ri_unpack(object$coefficients, n_profiles, spec)
  layout <- .multilpa_sequence_layout(object$group_index, object$time_values,
                                      object$n_groups, object$occasions)
  n_groups <- nrow(layout$slot)
  eta <- stats::rnorm(n_groups)
  states <- matrix(NA_integer_, n_groups, layout$n_occasions)
  states[, 1L] <- .latents_draw_rows(matrix(exp(parameters$log_initial), n_groups,
                                            n_profiles, byrow = TRUE))
  # Each occasion's state depends on the previous one: the draw is
  # vectorized over persons and sequential over occasions.
  invisible(lapply(seq_len(layout$n_occasions)[-1L], function(t) {
    states[, t] <<- .latents_draw_rows(
      exp(parameters$log_transition[states[, t - 1L], , drop = FALSE]))
  }))
  observed <- !is.na(layout$slot)
  rows <- layout$slot[observed]
  profile <- integer(nrow(design))
  profile[rows] <- states[observed]
  person <- integer(nrow(design))
  person[rows] <- row(layout$slot)[observed]
  linear <- parameters$intercepts[profile, , drop = FALSE] +
    outer(eta[person], parameters$loadings)
  n_rows <- nrow(design)
  data <- design[spec$items]
  invisible(lapply(seq_len(spec$n_items), function(item) {
    name <- spec$items[item]
    eta_item <- linear[, item]
    drawn <- switch(spec$family[item],
      binary = 1L + stats::rbinom(n_rows, 1L, stats::plogis(eta_item)),
      ordinal = .latents_draw_rows(
        .lta_ri_ordinal(eta_item, parameters$category[[item]])$probabilities),
      count = stats::rpois(n_rows, exp(eta_item)),
      continuous = stats::rnorm(n_rows, eta_item,
                                sqrt(parameters$variance[profile, item])))
    if (spec$family[item] %in% c("binary", "ordinal")) {
      labels <- object$categorical_levels[[name]]
      drawn <- factor(labels[drawn], levels = labels)
    }
    data[[name]] <<- .latents_simulated_column(drawn, design[[name]])
  }))
  list(data = data, profile = profile, group_class = NULL)
}
