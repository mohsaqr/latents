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
#' @return One string: `"continuous_time"`, `"occasion_profiles"`,
#'   `"factor_categorical"`,
#'   `"factor_structural"`, `"known"`, `"random_intercept"`, `"transition"`,
#'   `"additive"`, `"covariates"`, `"cross_level"` or `"profile"`.
#' @noRd
.latents_simulate_kind <- function(object) {
  if (inherits(object, "multilpa_ct_lta")) return("continuous_time")
  if (inherits(object, "latents_occasion_profiles")) return("occasion_profiles")
  if (inherits(object, "latents_fmm_categorical")) return("factor_categorical")
  if (inherits(object, "latents_fmm_structural")) return("factor_structural")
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
#' a region the fit does not record. A fit of person-centred or person-scaled
#' indicators models deviations that no independent draw reproduces.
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
  } else if ("person" %in% c(object$centering, object$scaling)) {
    # A model of person-centred (or person-scaled) indicators describes each
    # unit's deviations from its own mean, which sum to zero within the unit:
    # independent draws from it are not such deviations, and adding the
    # fitted unit means back does not give data whose centring returns them.
    paste("the indicators were centred or scaled within persons",
          "(`centering = \"person\"` or `scaling = \"person\"`), and a draw",
          "from the model of those deviations cannot be put back on the scale",
          "of the data. Centre the data yourself and fit with",
          "`centering = \"none\"` to simulate")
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
    continuous_time = .lta_ct_simulate(object, design),
    occasion_profiles = .lop_simulate(object, design),
    factor_categorical = .fmc_simulate(object, design),
    factor_structural = .fms_simulate(object, design),
    known = .latents_known_simulate(object, design),
    random_intercept = .lta_ri_simulate(object, design),
    transition = .lta_simulate_truth(object, design, carry_missing = FALSE),
    additive = .additive_simulate_truth(object),
    covariates = .multilpa_cov_simulate_truth(object, design),
    profile = .multilpa_simulate_truth(object))
  data <- design
  # The model was fitted to centred and scaled indicators; the draw goes back
  # to the scale of the data, so that the same centring and scaling of the
  # draw give the model's own scale again.
  values <- .latents_simulate_input_scale(object, drawn$data)
  # Joined items are split back into the caller's columns. A design rebuilt
  # from the fit holds the joined column instead: it takes the drawn pairs.
  pairs <- object$local_dependence
  joined <- if (is.null(pairs)) character() else
    intersect(pairs$name, intersect(names(values), names(data)))
  joint_values <- values[joined]
  if (!is.null(pairs)) values <- .latents_split_simulated_pairs(values, pairs)
  indicators <- .latents_simulate_indicators(object)
  replaced <- intersect(setdiff(names(values), c(object[["id"]], object[["time"]])),
                        indicators)
  absent <- setdiff(replaced, names(data))
  present <- intersect(replaced, names(data))
  data[present] <- lapply(present, function(name) {
    .latents_simulated_column(values[[name]], data[[name]])
  })
  # The two items of a pair the design holds only joined are added as drawn.
  data[absent] <- lapply(values[absent], as.character)
  data[joined] <- Map(function(value, column) {
    value <- if (is.factor(column)) factor(value, levels = levels(column)) else value
    attr(value, "latents_pair") <- attr(column, "latents_pair", exact = TRUE)
    attr(value, "latents_independent") <- attr(column, "latents_independent", exact = TRUE)
    value
  }, lapply(joint_values, as.character), data[joined])
  n_group_classes <- object$n_group_classes %||% length(object$group_probabilities)
  group_class <- if (identical(kind, "additive") ||
                     (!identical(kind, "known") && isTRUE(n_group_classes > 1L))) {
    as.integer(drawn$group_class)
  }
  list(data = data,
       class = if (!identical(kind, "additive")) as.integer(drawn$profile),
       group_class = group_class)
}

#' A draw on the scale of the data the model was fitted to
#'
#' A fit with `centering = "grand"` or `scaling = "grand"` holds its means
#' and variances on the transformed scale, and so does a draw from them. The
#' draw is multiplied by the fitted scales and the fitted offsets are added,
#' the transform undone in reverse order (as `.multilpa_uncentered_indicators()`
#' undoes it for the fitted data).
#' @param object A fitted model.
#' @param values The drawn data.
#' @return `values`, its continuous indicators on the input scale.
#' @noRd
.latents_simulate_input_scale <- function(object, values) {
  scales <- object$scaling_factors
  offsets <- object$centering_offsets
  if (is.null(scales) && is.null(offsets)) return(values)
  stopifnot("a draw is put back from grand centring and scaling only" =
              (is.null(scales) || nrow(scales) == 1L) &&
              (is.null(offsets) || nrow(offsets) == 1L))
  transformed <- intersect(colnames(scales %||% offsets), names(values))
  values[transformed] <- lapply(transformed, function(name) {
    scale <- if (is.null(scales)) 1 else scales[1L, name]
    offset <- if (is.null(offsets)) 0 else offsets[1L, name]
    values[[name]] * scale + offset
  })
  values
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
#' A column the caller stored as text stays text, a logical one logical, and
#' an integer one integer unless a drawn count exceeds the integer range.
#' @param drawn The drawn values.
#' @param column The data's column.
#' @return The drawn values, typed as `column`.
#' @noRd
.latents_simulated_column <- function(drawn, column) {
  drawn <- .latents_as_column_type(drawn, column)
  if (is.character(column)) return(as.character(drawn))
  # A joined item's draw is split into text labels of its two items.
  if (is.character(drawn) && is.numeric(column)) drawn <- as.numeric(drawn)
  if ((is.character(drawn) || is.factor(drawn)) && is.logical(column)) {
    return(as.logical(as.character(drawn)))
  }
  if (is.factor(column) && !is.factor(drawn)) {
    return(factor(as.character(drawn), levels = levels(column),
                  ordered = is.ordered(column)))
  }
  # A whole number beyond the integer range (a large count) stays a double.
  if (is.integer(column) && is.numeric(drawn) &&
      isTRUE(all(drawn == round(drawn), na.rm = TRUE)) &&
      isTRUE(all(abs(drawn) <= .Machine$integer.max, na.rm = TRUE))) {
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
    # Read around the one colon: strsplit() drops a trailing empty category.
    label <- as.character(values[[name]])
    values[[pairs$item_1[at]]] <<- sub(":.*$", "", label)
    values[[pairs$item_2[at]]] <<- sub("^[^:]*:", "", label)
  }))
  values
}

#' Draws of `n` units from a fitted model's design
#'
#' A unit is what the model draws independently: a row of a single-level
#' model, a group of a multilevel one, a person of a transition model, and a
#' cluster with all its persons when the transition model's group classes are
#' classes of clusters (the persons of a cluster share its class). Draws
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
  # The rows of every unit, found once; each chosen unit then takes its rows
  # of its own copy, in the order chosen.
  rows_of <- split(seq_len(nrow(design)), factor(unit, levels = seq_len(n_units)))
  sizes <- lengths(rows_of)[unit_of]
  rows <- unlist(rows_of[unit_of], use.names = FALSE)
  copy_of_row <- rep(copy_of, sizes)
  pieces <- lapply(seq_len(copies), function(copy) which(copy_of_row == copy))
  position <- order(unlist(pieces, use.names = FALSE))
  take <- function(field) {
    if (is.null(draws[[1L]][[field]])) return(NULL)
    unlist(lapply(seq_len(copies), function(copy) {
      draws[[copy]][[field]][rows[pieces[[copy]]]]
    }), use.names = FALSE)[position]
  }
  data <- do.call(rbind, lapply(seq_len(copies), function(copy) {
    draws[[copy]]$data[rows[pieces[[copy]]], , drop = FALSE]
  }))[position, , drop = FALSE]
  row.names(data) <- NULL
  if (!is.null(unit_column)) {
    # The persons of a cluster are renumbered with it: a cluster drawn twice
    # is two clusters of different persons.
    nested <- .latents_simulate_nested_column(object)
    new_unit <- rep(seq_along(chosen), sizes)
    if (!is.null(nested)) {
      person <- paste(new_unit, match(data[[nested]], unique(data[[nested]])), sep = "\r")
      data[[nested]] <- match(person, unique(person))
    }
    data[[unit_column]] <- new_unit
  }
  list(data = data, class = take("class"), group_class = take("group_class"))
}

#' The column naming a fit's independent units, `NULL` when they are rows
#' @param object A fitted model.
#' @return A column name or `NULL`.
#' @noRd
.latents_simulate_unit_column <- function(object) {
  if (inherits(object, "multilpa_known_class")) return(NULL)
  # Group classes of clusters: a cluster is drawn with all its persons.
  if (inherits(object, "multilpa_lta") && !is.null(object$designs$cluster)) {
    return(object$designs$cluster$name)
  }
  # Exact names: `$` matches partially, and a fit without `id` may hold
  # another field that begins with it (a structural factor mixture's
  # `identified`), which is not a column.
  id <- object[["id"]]
  if (isTRUE(object[["single_level"]]) || is.null(id)) return(NULL)
  if (identical(object[["n_groups"]], object[["n_observations"]]) &&
      identical(id, ".observation")) return(NULL)
  id
}

#' The column naming the units nested in a fit's independent units
#' @param object A fitted model.
#' @return The person column of a transition model whose group classes are
#'   classes of clusters; `NULL` otherwise.
#' @noRd
.latents_simulate_nested_column <- function(object) {
  if (inherits(object, "multilpa_lta") && !is.null(object$designs$cluster)) object$id
}

#' Refuse data whose columns the draw's own columns would overwrite
#' @param design The fitted data.
#' @return `NULL`, invisibly; raises `latents_bad_data`.
#' @noRd
.latents_simulate_check_names <- function(design) {
  taken <- intersect(c("sim", "true_class", "true_group_class"), names(design))
  if (length(taken) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "simulate() adds the columns `sim`, `true_class` and `true_group_class`,",
    "and the fitted data already have %s. Rename %s and refit."),
    paste(sprintf("`%s`", taken), collapse = ", "),
    if (length(taken) > 1L) "them" else "it"),
    class = "latents_bad_data", call = NULL))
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
  .latents_simulate_check_names(design)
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
#' @description
#' The `simulate()` method draws new data sets from a fitted model. It first
#' draws the classes from the fitted class probabilities, and then it draws
#' every indicator from that class's fitted distribution.
#'
#' The simulation keeps the conditioning design of the original fit. That
#' design includes the units and group sizes, the occasions of a transition
#' model, the covariates for membership, transitions, and direct effects, and
#' any known classes. The returned table includes the class each row came from,
#' so you can refit the data and compare estimated and true classes.
#'
#' @details
#' ## Indicator and model distributions
#'
#' Each indicator type is drawn from its fitted distribution. Continuous
#' indicators follow normal or censored normal distributions with the fit's
#' covariance structure, chosen covariances, and direct effects, and two items
#' with a local dependence are drawn jointly. Categorical and count indicators
#' use nominal, binary, ordinal (adjacent-category or cumulative), Poisson,
#' negative binomial, or zero-inflated distributions.
#'
#' Constraints from the fitted model carry through to the draws. A factor
#' mixture from [fmm()] draws from each profile's implied covariance.
#' Transition models with a random intercept draw each person's intercept from
#' the standard normal. Continuous-time models draw each state from the
#' transition probabilities of the fitted intensities over the gap to the next
#' observation, at the observation times and covariates of the data. Factor
#' mixtures of categorical indicators draw each row's factor before its
#' responses. Factor mixtures with membership covariates, factor regressions,
#' or direct effects draw the profile from its covariates' multinomial logit
#' and the indicators from the profile's structural equations.
#'
#' A cross-level family, a fit with a noise component, and a fit whose data are
#' not stored and cannot be rebuilt are not simulated.
#'
#' ## Cluster-level effects
#'
#' Three cluster-effect specifications accept `nsim` and `seed` without `n`,
#' and they draw clusters first. Class and profile models with a random class
#' logit (`random_membership`) and transition models with random logits
#' (`random_logits`) draw standard normal cluster effects before classes. A
#' two-level factor mixture ([fmm()] with `cluster`) draws cluster factors and
#' logit effects, or cluster classes, and returns the cluster column with the
#' drawn indicators, binary ones coded as `0` and `1` (`1` for the higher
#' fitted value).
#'
#' ## Scaling and centering
#'
#' Simulated values stay on the scale of the fitted data. Models fitted with
#' `centering = "grand"` or `scaling = "grand"` draw on the transformed scale
#' and map back with the fitted offsets and scales, so that fitting the same
#' model to a draw centres and scales it as the fit did. Models with
#' person-centred or person-scaled indicators are not simulated because such a
#' model describes each unit's deviations from its own mean, which independent
#' draws are not.
#'
#' @param object A fitted model returned by [lpa()], [lca()], [multilpa()],
#'   [multilca()], [fmm()], or [lta()]. It supplies the fitted parameters,
#'   conditioning variables, and data structure for drawing new samples.
#' @param nsim The number of simulated data sets to draw and stack in the
#'   output. The default is `1`, and increasing it returns more replicates in one
#'   table.
#' @param seed A random seed for reproducible draws. By default it is `NULL`,
#'   which continues the current random stream, whereas a whole number sets the
#'   seed and restores the caller's stream afterward.
#' @param n The number of units in each simulated data set. By default it is
#'   `NULL`, which keeps the fitted sample size; a supplied value sets the count
#'   of rows of a single-level model, groups of a multilevel one, persons of a
#'   transition model, or its clusters (each with all its persons when the group
#'   classes of [lta()] are classes of clusters). The `N` units of the fitted
#'   design are sampled at random, each at most `ceiling(n / N)` times with a
#'   separate draw each time, and renumbered `1..n`.
#' @param ... Not used. An argument given here raises a warning.
#' @return
#' The function returns a data frame that stacks all simulated data sets row by
#' row.
#'
#' * `sim`: Identifies the simulated data set from `1` to `nsim`.
#' * Fitted data columns: Contain every indicator drawn from the model, also
#'   where the fitted data are missing, alongside the other columns as fitted.
#'   A person excluded by a continuous-time transition model, having no
#'   observed indicator, keeps missing indicators and has no class.
#' * `true_class`: Records the class, profile, or transition state from which
#'   the row was drawn. It is omitted when a model has only group classes
#'   (`family = "additive"`).
#' * `true_group_class`: Records the group class when the model has more than
#'   one group class.
#'
#' The fitted data may not already have a column named `sim`, `true_class`, or
#' `true_group_class`.
#'
#' A `seed` attribute records the random state, matching standard `simulate()`
#' behaviour. Column types match the fitted data, except counts outside the
#' integer range, which are returned as doubles.
#' @seealso
#' [monte_carlo()] simulates and refits many data sets; [bootstrap_lrt()]
#' simulates from a fitted null model.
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
    values <- .latents_simulate_input_scale(object$views[[class]], drawn$data)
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
  if (!is.null(spec$extension)) return(.lta_rix_simulate(object, design))
  n_profiles <- object$n_profiles
  parameters <- .lta_ri_unpack(object$coefficients, n_profiles, spec)
  layout <- .multilpa_sequence_layout(object$group_index, object$time_values,
                                      object$n_groups, object$occasions)
  n_groups <- nrow(layout$slot)
  eta <- stats::rnorm(n_groups)
  states <- matrix(NA_integer_, n_groups, layout$n_occasions)
  # Transitions per occasion or under covariates: each person's own, from
  # the designs of the person's response pattern.
  chain <- if (!is.null(object$chain)) .lta_ri_chain(parameters, object$chain)
  pattern <- object$pattern_of_group
  states[, 1L] <- .latents_draw_rows(if (is.null(chain)) {
    matrix(exp(parameters$log_initial), n_groups, n_profiles, byrow = TRUE)
  } else if (nrow(chain$initial) == 1L) {
    matrix(chain$initial, n_groups, n_profiles, byrow = TRUE)
  } else chain$initial[pattern, , drop = FALSE])
  # A stayer starts from the stayers' distribution and keeps its profile.
  stayer <- if (isTRUE(object$mover_stayer)) {
    stats::runif(n_groups) < object$stayer_probability
  } else rep(FALSE, n_groups)
  if (any(stayer)) {
    states[stayer, 1L] <- .latents_draw_rows(matrix(
      exp(parameters$log_stayer_initial), sum(stayer), n_profiles, byrow = TRUE))
  }
  # Each occasion's state depends on the previous one: the draw is
  # vectorized over persons and sequential over occasions.
  invisible(lapply(seq_len(layout$n_occasions)[-1L], function(t) {
    origin <- states[, t - 1L]
    move <- chain$transition[[t - 1L]]
    states[, t] <<- .latents_draw_rows(if (!is.null(parameters$log_second) && t > 2L) {
      # Second order: from the pair of the profile before and the current one.
      exp(parameters$log_second[(states[, t - 2L] - 1L) * n_profiles + origin, ,
                                drop = FALSE])
    } else if (is.null(chain)) {
      exp(parameters$log_transition[origin, , drop = FALSE])
    } else if (ncol(move) == n_profiles) {
      move[origin, , drop = FALSE]
    } else {
      # A person's cells of the origin, one per destination.
      matrix(move[cbind(rep(pattern, times = n_profiles),
                        (rep(seq_len(n_profiles), each = n_groups) - 1L) * n_profiles +
                          rep(origin, times = n_profiles))], n_groups, n_profiles)
    })
    states[stayer, t] <<- origin[stayer]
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
