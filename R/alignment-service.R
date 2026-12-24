# The alignment service: matching one fit's class labels to another's, and
# relabelling a fit exactly.
#
# A mixture's labels are arbitrary. Bootstrap replicates, imputations and
# refits from other seeds come back with their profiles and group classes in
# whatever order their EM happened to settle, so every verb that compares or
# averages fits has to put them on one labelling first. That is three steps,
# and each lives here once:
#
#   signature   what a class looks like, on a scale-free footing
#               (`.latents_measurement_signature()`, plus the group-class
#               signatures);
#   matching    the permutation that best maps one signature onto another
#               (`.multilpa_match_order()`), exhaustive up to seven classes;
#   permuting   relabelling every class-indexed block so the likelihood is
#               unchanged, which for baseline-category logits means rebasing
#               on the new reference class (`.latents_rebase_logits()`).
#
# The engines keep what is particular to their parameters: the transition
# models relabel their own logits (lta-bootstrap.R) and the regression and
# growth mixtures their own blocks (mixture-regression-starts.R,
# growth-mixture.R); they call the primitives here.

#' Every permutation of `seq_len(k)`
#'
#' @param k A single positive integer.
#' @return A matrix with `factorial(k)` rows, one permutation per row.
#' @noRd
.multilpa_permutations <- function(k) {
  stopifnot("`k` must be a single positive integer" =
              length(k) == 1L && is.finite(k) && k >= 1 && k == floor(k))
  k <- as.integer(k)
  if (k == 1L) return(matrix(1L, 1L, 1L))
  smaller <- .multilpa_permutations(k - 1L)
  orders <- do.call(rbind, lapply(seq_len(k), function(position) {
    remaining <- seq_len(k)[-position]
    cbind(position, matrix(remaining[smaller], nrow(smaller)))
  }))
  ## `cbind()` names the first column after the scalar it was given, and a
  ## dimname here would travel into every row `apply()` hands out.
  dimnames(orders) <- NULL
  orders
}

#' The order that best matches one set of profiles to another
#'
#' Exhaustive for the profile counts latent profile analysis actually uses; a
#' greedy nearest match above that, because `factorial(k)` stops being free.
#' Both signatures arrive already in comparable units, so nothing is rescaled
#' here; see `.latents_measurement_signature()` for why that scaling is its job.
#'
#' @param reference,candidate Profiles-by-features matrices with the same shape.
#' @param allowed `NULL`, or a function of an order returning whether that
#'   relabelling describes the same model (constraints that pin classes); the
#'   best allowed order is chosen, and the identity, always allowed, when the
#'   greedy match above seven classes is not.
#' @return An integer vector `order` with `candidate[order, ]` matched to
#'   `reference`.
#' @noRd
.multilpa_match_order <- function(reference, candidate, allowed = NULL) {
  stopifnot("the two signatures must have the same shape" =
              is.matrix(reference) && is.matrix(candidate) &&
              identical(dim(reference), dim(candidate)),
            "`allowed` must be NULL or a function" =
              is.null(allowed) || is.function(allowed))
  k <- nrow(reference)
  if (k == 1L) return(1L)
  cost <- vapply(seq_len(k), function(j) {
    rowSums(sweep(reference, 2L, candidate[j, ], "-")^2)
  }, numeric(k))
  if (k <= 7L) {
    orders <- .multilpa_permutations(k)
    if (!is.null(allowed)) {
      kept <- vapply(seq_len(nrow(orders)), function(i) isTRUE(allowed(orders[i, ])),
                     logical(1))
      orders <- orders[kept | apply(orders, 1L, identical, seq_len(k)), , drop = FALSE]
    }
    total <- vapply(seq_len(nrow(orders)), function(i) {
      sum(cost[cbind(seq_len(k), orders[i, ])])
    }, numeric(1))
    return(as.integer(orders[which.min(total), ]))
  }
  # Greedy: give each reference profile its closest unclaimed candidate, taking
  # the most decisive pairing first so an obvious match is not spent elsewhere.
  greedy <- Reduce(function(state, i) {
    choice <- which(state$available)[which.min(cost[i, state$available])]
    state$order[i] <- choice
    state$available[choice] <- FALSE
    state
  }, order(apply(cost, 1L, min)),
  init = list(order = integer(k), available = rep(TRUE, k)))$order
  if (is.null(allowed) || isTRUE(allowed(greedy))) greedy else seq_len(k)
}

#' Restrictions in a form that does not depend on the names of their sets
#'
#' A table of restrictions fixes some parameters and ties others in named
#' sets. Two tables are the same model when they fix the same parameters to
#' the same values and tie the same groups of parameters, whatever the sets
#' are called: set "a" tying two means of class 1 and set "b" tying them in
#' class 2 is, after the classes are swapped, set "b" in class 1 and set "a"
#' in class 2, the same model (review M3, C7).
#' @param key One string per row naming the parameter it restricts.
#' @param value The fixed value, `NA` when the row is not fixed.
#' @param equal The set name, `NA` when the row is in no set.
#' @return A list with the sorted fixed `parameter value` strings and the
#'   sorted member lists of the sets.
#' @noRd
.latents_restriction_canonical <- function(key, value, equal) {
  fixed <- !is.na(value)
  tied <- !is.na(equal)
  sets <- vapply(split(key[tied], equal[tied]), function(members) {
    paste(sort(members), collapse = "\n")
  }, character(1))
  list(fixed = sort(paste(key[fixed], value[fixed], sep = "\r")),
       sets = sort(unname(sets)))
}

#' Does a relabelling of the classes keep a table of restrictions?
#' @param table The restrictions, with `value` and `equal`.
#' @param key_of A function of an order (new class `j` is old class
#'   `order[j]`) returning each row's parameter key under that relabelling.
#' @param order The relabelling.
#' @return A single logical.
#' @noRd
.latents_restrictions_kept <- function(table, key_of, order) {
  identity <- seq_along(order)
  identical(.latents_restriction_canonical(key_of(identity), table$value, table$equal),
            .latents_restriction_canonical(key_of(order), table$value, table$equal))
}

#' Does a relabelling keep a fit's response-probability constraints?
#'
#' As `.latents_constraints_preserved()` (R/constraints.R), with equality
#' sets compared up to their names.
#' @param compiled A fit's `constraints`, or `NULL`.
#' @param order New class `j` is old class `order[j]`.
#' @return A single logical; `TRUE` without constraints.
#' @noRd
.latents_restrictions_preserved_probabilities <- function(compiled, order) {
  if (is.null(compiled)) return(TRUE)
  table <- compiled$table
  .latents_restrictions_kept(table, function(order) {
    paste(match(table$class, order), table$indicator, table$category, sep = "\r")
  }, order)
}

#' Does a relabelling keep a fit's mean, variance and proportion constraints?
#'
#' As `.latents_parameter_constraints_preserved()`
#' (R/parameter-constraints.R), with equality sets compared up to their names.
#' @param compiled A fit's `parameter_constraints`, or `NULL`.
#' @param order New class `j` is old class `order[j]`.
#' @return A single logical; `TRUE` without constraints.
#' @noRd
.latents_restrictions_preserved_parameters <- function(compiled, order) {
  if (is.null(compiled)) return(TRUE)
  table <- compiled$table
  # Under equal variances a variance row names its indicator, not its class.
  shared <- identical(compiled$variance_model, "equal") & table$parameter == "variance"
  .latents_restrictions_kept(table, function(order) {
    paste(table$parameter, ifelse(shared, 0L, match(table$class, order)), table$indicator,
          sep = "\r")
  }, order)
}

#' Does a relabelling keep a transition fit's initial and transition constraints?
#'
#' Both the profile moved from and the one moved to are relabelled.
#' @param compiled A fit's `transition_constraints`, or `NULL`.
#' @param order New profile `j` is old profile `order[j]`.
#' @return A single logical; `TRUE` without constraints.
#' @noRd
.latents_restrictions_preserved_transitions <- function(compiled, order) {
  if (is.null(compiled)) return(TRUE)
  table <- compiled$table
  .latents_restrictions_kept(table, function(order) {
    paste(table$parameter, match(table$from, order), match(table$to, order), sep = "\r")
  }, order)
}

#' What a class looks like, for matching one fit's classes to another's
#'
#' Replicates, imputations and refits come back with their classes in whatever
#' order the EM happened to label them, so they have to be matched to a
#' reference before they can be compared. The signature is what the matching
#' reads: per measurement block, the class means, each categorical indicator's
#' response probabilities, the ordinal category probabilities and the count
#' means and negative-binomial spread features, side by side, and optionally
#' a mixing column. Class-varying direct effects join them, standardized
#' (`.latents_varying_effect_signature()`).
#'
#' Every column is put in units where a difference of one is a large
#' difference. Means are divided by the indicator's own within-class standard
#' deviation, taken from `scales` so that the two signatures are measured the
#' same way; probabilities are already on that scale and are left alone; count
#' means are divided by their standard deviation under the reference's count
#' model. Negative-binomial variances also contribute log1p ratios to that same
#' reference variance, so equal-mean classes can be distinguished by spread
#' while zero-mean distributions keep finite signatures.
#' Standardizing a column by its spread *across classes* instead is
#' what an earlier version did, and it is wrong: two classes that happen to be
#' mixed half and half give that column a spread near zero, and dividing by it
#' turns a difference of 0.02 in a mixing proportion into the term that decides
#' the match.
#'
#' The profile, covariate and transition models measure their classes with the
#' same blocks and differed only in the mixing column, so they share this one
#' builder: the constant mixing probabilities of a profile fit, the posterior
#' share of a covariate fit (which has no constant mixing), and none for a
#' transition fit (whose class shares vary by occasion).
#'
#' @param blocks A list of measurement blocks, each a list with any of
#'   `means`, `response_probabilities`, `ordinal_intercepts`,
#'   `ordinal_locations`, `count_means`, `count_dispersion` (a fitted profile
#'   model is such a block).
#' @param scales The reference's blocks, in the same order, carrying the
#'   `variances`, `count_means`, `count_dispersion` and `n_profiles` the
#'   columns are scaled by.
#' @param mixing `NULL`, or one number per class appended as the last column.
#'   A weak identifier on its own and a tie-breaker next to the measurement, so
#'   it is kept on its natural scale where it can never outvote the means.
#' @return A classes-by-features numeric matrix, or `NULL` when there is
#'   neither measurement nor mixing to match on.
#' @noRd
.latents_measurement_signature <- function(blocks, scales, mixing = NULL) {
  stopifnot("`blocks` and `scales` must be lists of the same length" =
              is.list(blocks) && is.list(scales) && length(blocks) == length(scales))
  features <- unlist(lapply(seq_along(blocks), function(b) {
    block <- blocks[[b]]
    scale <- scales[[b]]
    parts <- list()
    if (length(block$means) > 0L && ncol(block$means) > 0L) {
      spread <- sqrt(colMeans(scale$variances))
      spread[!is.finite(spread) | spread <= 0] <- 1
      parts$means <- sweep(unname(block$means), 2L, spread, "/")
      # Equal means do not make two Gaussian profiles equivalent: their
      # dispersion can identify them. Log variance ratios are unit invariant.
      parts$spread <- log(sweep(unname(block$variances), 2L,
                                spread^2, "/"))
      if (!is.null(block$covariances)) {
        dimension <- ncol(block$means)
        lower <- lower.tri(matrix(0, dimension, dimension))
        if (any(lower)) {
          correlations <- vapply(seq_len(nrow(block$means)), function(k) {
            covariance <- matrix(block$covariances[, , k], dimension, dimension)
            stats::cov2cor(covariance)[lower]
          }, numeric(sum(lower)))
          parts$correlation <- matrix(correlations, nrow(block$means),
                                      sum(lower), byrow = TRUE)
        }
      }
    }
    if (length(block$response_probabilities) > 0L) {
      parts$response <- do.call(cbind, lapply(block$response_probabilities, unname))
    }
    # Classes may differ in their class-varying direct effects alone.
    parts$slopes <- .latents_varying_effect_signature(block, scale)
    c(parts, .multilpa_extra_signature(block, scale))
  }), recursive = FALSE)
  if (!is.null(mixing)) features$mixing <- matrix(mixing, ncol = 1L)
  do.call(cbind, features)
}

#' Ordinal probabilities, count means and NB spreads, censored means and
#' variances for label matching
#' @param x,reference Fitted models with the same extra indicators.
#' @return A list of profiles-by-features matrices.
#' @noRd
.multilpa_extra_signature <- function(x, reference) {
  blocks <- list()
  if (length(x$ordinal_intercepts) > 0L) {
    blocks$ordinal <- do.call(cbind, lapply(seq_along(x$ordinal_intercepts), function(j) {
      exp(.latents_ordinal_log_probabilities(x$ordinal_intercepts[[j]],
                                            x$ordinal_locations[, j], x$extra_data))
    }))
  }
  if (length(x$count_means) > 0L) {
    variance <- reference$count_means
    if (length(reference$count_dispersion) > 0L) {
      dispersion <- reference$count_dispersion
      if (nrow(dispersion) == 1L) {
        dispersion <- dispersion[rep(1L, nrow(reference$count_means)), , drop = FALSE]
      }
      variance <- variance + dispersion * reference$count_means^2
    }
    spread <- sqrt(colMeans(variance))
    spread[!is.finite(spread) | spread <= 0] <- 1
    blocks$count <- sweep(unname(x$count_means), 2L, spread, "/")
    if (length(x$count_dispersion) > 0L) {
      dispersion <- x$count_dispersion
      if (nrow(dispersion) == 1L) {
        dispersion <- dispersion[rep(1L, nrow(x$count_means)), , drop = FALSE]
      }
      variance <- x$count_means + dispersion * x$count_means^2
      blocks$count_spread <- log1p(sweep(unname(variance), 2L, spread^2, "/"))
    }
    if (length(x$count_inflation) > 0L) blocks$count_inflation <- unname(x$count_inflation)
  }
  if (length(x$censored_means) > 0L) {
    spread <- sqrt(colMeans(reference$censored_variances))
    spread[!is.finite(spread) | spread <= 0] <- 1
    blocks$censored <- sweep(unname(x$censored_means), 2L, spread, "/")
    # As for the normal variances: equal means do not make two profiles
    # equivalent, and log variance ratios are unit invariant.
    blocks$censored_spread <- log(sweep(unname(x$censored_variances), 2L, spread^2, "/"))
  }
  blocks
}


#' What a profile model's profile looks like, for matching
#'
#' The measurement signature of a profile model, with its mixing
#' probabilities as the tie-breaking column.
#'
#' @param x A fitted `multilpa` model.
#' @param reference The fit whose scale both signatures are measured in.
#' @return A profiles-by-features numeric matrix.
#' @noRd
.multilpa_profile_signature <- function(x, reference = x) {
  stopifnot(inherits(x, "multilpa"), inherits(reference, "multilpa"))
  .latents_measurement_signature(list(x), list(reference),
                                 mixing = colMeans(x$profile_probabilities))
}

#' What a covariate fit's profile looks like, for matching
#'
#' As `.multilpa_profile_signature()`, with the profile's overall share taken
#' from the posteriors, since a covariate fit has no constant mixing
#' probabilities.
#' @param x,reference `multilpa_covariates` fits.
#' @return A profiles-by-features matrix.
#' @noRd
.multilpa_cov_profile_signature <- function(x, reference = x) {
  .latents_measurement_signature(list(x), list(reference),
                                 mixing = colMeans(x$subject_posteriors))
}

#' What a profile model's group class looks like, for matching
#'
#' The profile mixture the group class carries, next to its share of the
#' groups. Read after the profiles are aligned, since the mixture is only
#' comparable once they agree.
#' @param x A fitted `multilpa` model.
#' @return A group-classes-by-features matrix.
#' @noRd
.multilpa_group_signature <- function(x) {
  cbind(x$profile_probabilities, x$group_probabilities)
}

#' What a covariate fit's group class looks like, for matching
#'
#' The profile mixture a group class implies, averaged over the observed
#' covariates, next to the class's share of the groups. Read after the profiles
#' are aligned, since the mixture is only comparable once they agree.
#' @param x A `multilpa_covariates` fit.
#' @return A group-classes-by-features matrix.
#' @noRd
.multilpa_cov_group_signature <- function(x) {
  mixtures <- t(vapply(x$profile_design, function(design) {
    colMeans(.multilpa_softmax(design, x$profile_coefficients))
  }, numeric(x$n_profiles)))
  cbind(matrix(mixtures, x$n_group_classes), colMeans(x$group_posteriors))
}

#' Relabel baseline-category logits, rebasing on the new reference class
#'
#' Membership and initial-state logits are contrasts against a reference
#' class, the last (profile and covariate models, transitions) or the first
#' (regression and growth mixtures). Relabelling can move a different class
#' into the reference position, so reordering the columns is not enough: the
#' full logits (the reference's column being zero) are reordered and the new
#' reference's column is subtracted from every column, which leaves every
#' class probability unchanged. Each engine had its own copy of this; the
#' arithmetic here is theirs, one subtraction per entry, so the relabelled
#' values are bit-identical to what they computed.
#'
#' @param full A matrix of full logits, one column per class, the reference's
#'   column included.
#' @param order Integer permutation: new class `j` is old class `order[j]`.
#' @param reference `"last"` or `"first"`: which position is the reference
#'   after relabelling.
#' @return `full` with its columns reordered and rebased, the reference
#'   column zero.
#' @noRd
.latents_rebase_logits <- function(full, order, reference = c("last", "first")) {
  reference <- match.arg(reference)
  stopifnot("`full` must be a matrix" = is.matrix(full),
            "`order` must be a permutation of the columns" =
              length(order) == ncol(full) && setequal(order, seq_len(ncol(full))))
  moved <- full[, order, drop = FALSE]
  moved - moved[, if (identical(reference, "last")) ncol(moved) else 1L]
}

#' Relabel extra-indicator parameters and restore the ordinal reference
#' @param x A fitted profile or covariate model.
#' @param order An integer permutation of its profiles.
#' @return The fit with extra parameters in the new chart.
#' @noRd
.multilpa_permute_extra <- function(x, order) {
  labels <- paste0("profile_", seq_len(x$n_profiles))
  if (length(x$ordinal_intercepts) > 0L) {
    locations <- x$ordinal_locations[order, , drop = FALSE]
    reference <- locations[nrow(locations), ]
    # The new reference profile's location moves into the intercepts:
    # a_k + (k - 1) eta for the adjacent-category model's intercepts a_2..a_K,
    # tau_k - eta for a cumulative model's thresholds.
    cumulative <- .latents_cumulative(x$extra_data)
    x$ordinal_intercepts <- lapply(seq_along(x$ordinal_intercepts), function(j) {
      intercepts <- x$ordinal_intercepts[[j]]
      if (cumulative) intercepts - reference[j] else
        intercepts + seq_along(intercepts) * reference[j]
    })
    names(x$ordinal_intercepts) <- x$ordinal
    x$ordinal_locations <- sweep(locations, 2L, reference, "-")
    rownames(x$ordinal_locations) <- labels
  }
  if (length(x$count_means) > 0L) {
    x$count_means <- x$count_means[order, , drop = FALSE]
    rownames(x$count_means) <- labels
  }
  if (length(x$count_dispersion) > 0L && nrow(x$count_dispersion) == x$n_profiles) {
    x$count_dispersion <- x$count_dispersion[order, , drop = FALSE]
    rownames(x$count_dispersion) <- labels
  }
  x <- .latents_reorder_positive(x, order, labels)
  blocks <- intersect(c("count_inflation", "censored_means", "censored_variances"),
                      names(x))
  x[blocks] <- lapply(x[blocks], function(block) {
    if (is.null(block)) return(block)
    block <- block[order, , drop = FALSE]
    rownames(block) <- labels
    block
  })
  # Class-varying direct effects belong to their classes and move with them
  # (review M3, D2); a shared effect has no class and stays.
  extra <- x$extra_data
  x$direct_effects <- .latents_permute_effect_values(extra$direct$effects,
                                                     x$direct_effects, order)
  x$location_effects <- .latents_permute_effect_values(extra$location_direct$effects,
                                                       x$location_effects, order)
  x$categorical_effects <- .latents_permute_effect_values(extra$item_direct$effects,
                                                          x$categorical_effects, order)
  x
}

#' Relabel the class-varying entries of a vector of direct effects
#'
#' A class-varying effect has one row per class in its carrier's effects
#' table, `class` its number; the row of new class `j` takes the value of the
#' same effect's row of old class `order[j]`. Shared effects (`class` `NA`)
#' keep their values, and every entry keeps its name, which names a row of
#' the table, not a value.
#' @param effects A carrier's effects table (with `class`), or `NULL`.
#' @param values The effects, one per row of `effects`, or `NULL`.
#' @param order Integer permutation: new class `j` is old class `order[j]`.
#' @return `values`, relabelled; unchanged without class-varying effects.
#' @noRd
.latents_permute_effect_values <- function(effects, values, order) {
  if (is.null(effects) || length(values) == 0L || is.null(effects$class) ||
      all(is.na(effects$class))) {
    return(values)
  }
  stopifnot("one effect per row of the effects table" = length(values) == nrow(effects))
  class <- effects$class
  varying <- !is.na(class)
  key <- do.call(paste, c(unname(as.list(effects[setdiff(names(effects), "class")])),
                          sep = "\r"))
  source <- seq_along(values)
  source[varying] <- match(paste(key[varying], order[class[varying]], sep = "\r"),
                           paste(key, class, sep = "\r"))
  stopifnot("every class-varying effect has a row in every class" = !anyNA(source))
  stats::setNames(unname(values)[source], names(values))
}

#' Class-varying direct effects as signature columns
#'
#' Two classes can share their means and differ in how a covariate moves an
#' indicator; their class-varying effects tell them apart. Each effect is put
#' in standardized units: per standard deviation of its covariate, and for a
#' continuous indicator per within-class standard deviation of the
#' indicator (from `reference`), as the means are. Ordinal, count and
#' categorical effects are already on a logit or log scale.
#' @param x A fit with direct effects.
#' @param reference The fit whose scale the columns are measured in.
#' @return A classes-by-effects matrix, or `NULL` without class-varying
#'   effects.
#' @noRd
.latents_varying_effect_signature <- function(x, reference) {
  extra <- x$extra_data
  n_profiles <- x$n_profiles %||% nrow(x$means)
  if (is.null(extra) || is.null(n_profiles)) return(NULL)
  columns <- function(effects, values, scale) {
    if (is.null(effects) || length(values) != nrow(effects) || is.null(effects$class)) {
      return(NULL)
    }
    varying <- !is.na(effects$class)
    if (!any(varying)) return(NULL)
    standardized <- unname(values) * scale
    # Rows come one per class, in class order, within each effect.
    matrix(standardized[varying][order(effects$class[varying], seq_len(sum(varying)))],
           n_profiles, byrow = TRUE)
  }
  direct <- extra$direct
  continuous <- if (!is.null(direct) && length(reference$variances) > 0L) {
    spread <- sqrt(colMeans(reference$variances))[direct$effects$column]
    spread[!is.finite(spread) | spread <= 0] <- 1
    covariate <- apply(direct$covariates[, direct$effects$covariate_column, drop = FALSE],
                       2L, stats::sd)
    columns(direct$effects, x$direct_effects, covariate / spread)
  }
  scales_of <- function(carrier, reference_carrier) {
    if (length(reference_carrier$scales) == length(carrier$scales)) reference_carrier$scales else
      carrier$scales
  }
  location <- columns(extra$location_direct$effects, x$location_effects,
                      scales_of(extra$location_direct, reference$extra_data$location_direct))
  item <- columns(extra$item_direct$effects, x$categorical_effects,
                  scales_of(extra$item_direct, reference$extra_data$item_direct))
  pieces <- Filter(Negate(is.null), list(continuous, location, item))
  if (length(pieces) == 0L) NULL else do.call(cbind, pieces)
}

#' Relabel the per-profile rows of a stored Gaussian diagnostics table
#'
#' The table is computed once at the end of the fit, one row per profile,
#' and is read back as stored; its rows must follow the profiles like the
#' parameter blocks do. Rows that belong to no profile keep their place.
#' @param table The fit's `gaussian_diagnostics` data frame, or `NULL`.
#' @param profile_order An integer permutation: new profile `j` is old
#'   profile `profile_order[j]`.
#' @return The table with its profile rows in the new order and relabelled.
#' @noRd
.latents_permute_gaussian_diagnostics <- function(table, profile_order) {
  if (is.null(table) || nrow(table) == 0L) return(table)
  labels <- paste0("profile_", seq_along(profile_order))
  old <- match(table$profile, labels)
  positions <- which(!is.na(old))
  new <- match(old[positions], profile_order)
  moved <- table[positions[base::order(new)], , drop = FALSE]
  moved$profile <- labels[sort(new)]
  table[positions, ] <- moved
  table
}

#' Reorder a fit's profile-indexed blocks
#' @param x A fitted `multilpa` model.
#' @param order An integer permutation of the profiles.
#' @return The fit, with every profile-indexed block in the new order.
#' @noRd
.multilpa_permute_profiles <- function(x, order) {
  stopifnot(inherits(x, "multilpa"),
            "`order` must be a permutation of the profiles" =
              identical(sort(as.integer(order)), seq_len(x$n_profiles)))
  x <- .multilpa_permute_extra(x, order)
  # Names given with label_profiles() move with their profiles.
  x <- .latents_permute_labelling(x, "profiles", order)
  # Constraints name classes by number, so they are renumbered with them.
  if (!is.null(x$constraints)) {
    x$constraints <- .latents_permute_constraints(x$constraints, order)
  }
  if (!is.null(x$parameter_constraints)) {
    x$parameter_constraints <- .latents_permute_parameter_constraints(
      x$parameter_constraints, order)
  }
  labels <- paste0("profile_", seq_len(x$n_profiles))
  x$means <- x$means[order, , drop = FALSE]
  rownames(x$means) <- labels
  x$variances <- x$variances[order, , drop = FALSE]
  rownames(x$variances) <- labels
  if (!is.null(x$standard_deviations)) {
    x$standard_deviations <- x$standard_deviations[order, , drop = FALSE]
    rownames(x$standard_deviations) <- labels
  }
  if (!is.null(x$covariances)) {
    x$covariances <- x$covariances[, , order, drop = FALSE]
    dimnames(x$covariances)[[3L]] <- labels
  }
  if (!is.null(x$loadings)) {
    x$loadings <- x$loadings[, , order, drop = FALSE]
    dimnames(x$loadings)[[3L]] <- labels
  }
  if (!is.null(x$factor_covariances)) {
    x$factor_covariances <- x$factor_covariances[, , order, drop = FALSE]
    dimnames(x$factor_covariances)[[3L]] <- labels
  }
  # The rotation of each profile's loadings (fmm(rotation = )) moves with them.
  x <- .latents_rotation_permute(x, order)
  x$profile_probabilities <- x$profile_probabilities[, order, drop = FALSE]
  colnames(x$profile_probabilities) <- labels
  responses <- x$response_probabilities %||% list()
  if (length(responses) > 0L) {
    x$response_probabilities <- lapply(responses, function(block) {
      reordered <- block[order, , drop = FALSE]
      rownames(reordered) <- labels
      reordered
    })
  }
  # The classes in which a pair is dependent are class numbers, which move
  # with their classes: old class `order[j]` is new class `j`.
  if (.latents_pairs_restricted(x$local_dependence)) {
    renumber <- function(classes) sort(match(classes, order))
    x$local_dependence$classes <- I(lapply(x$local_dependence$classes, renumber))
    x$local_dependence$independent <- I(lapply(x$local_dependence$independent, renumber))
    maps <- .latents_independent_maps(x$categorical_data)
    attr(x$categorical_data, "latents_independent") <- lapply(maps, function(map) {
      if (is.null(map)) return(NULL)
      map$profiles <- renumber(map$profiles)
      map
    })
  }
  # Everything indexed by profile moves, not only the parameter blocks. The
  # posteriors are columns and reorder like the rest; `subject_profiles` holds
  # labels rather than positions, so it takes the inverse permutation -- a case
  # on old profile `order[j]` is on new profile `j`. Permuting the parameters
  # while leaving the assignments behind would leave the fit self-inconsistent,
  # which is invisible to a caller that reads only parameters and wrong for one
  # that compares assignments.
  if (!is.null(x$subject_posteriors)) {
    x$subject_posteriors <- x$subject_posteriors[, order, drop = FALSE]
    colnames(x$subject_posteriors) <- labels
  }
  if (!is.null(x$subject_profiles)) {
    # A noise unit is profile 0, which no permutation of the profiles moves.
    x$subject_profiles <- match(x$subject_profiles, order, nomatch = 0L)
  }
  if (!is.null(x$effective_profile_counts)) {
    x$effective_profile_counts <- x$effective_profile_counts[order]
    names(x$effective_profile_counts) <- labels
  }
  x$gaussian_diagnostics <- .latents_permute_gaussian_diagnostics(x$gaussian_diagnostics, order)
  x
}

#' Reorder a fit's group-class-indexed blocks
#' @param x A fitted `multilpa` model.
#' @param order An integer permutation of the group classes.
#' @return The fit, with every group-class-indexed block in the new order.
#' @noRd
.multilpa_permute_group_classes <- function(x, order) {
  stopifnot(inherits(x, "multilpa"),
            "`order` must be a permutation of the group classes" =
              identical(sort(as.integer(order)), seq_len(x$n_group_classes)))
  x <- .latents_permute_labelling(x, "groups", order)
  labels <- paste0("group_class_", seq_len(x$n_group_classes))
  x$profile_probabilities <- x$profile_probabilities[order, , drop = FALSE]
  rownames(x$profile_probabilities) <- labels
  x$group_probabilities <- x$group_probabilities[order]
  names(x$group_probabilities) <- labels
  if (!is.null(x$group_posteriors)) {
    x$group_posteriors <- x$group_posteriors[, order, drop = FALSE]
    colnames(x$group_posteriors) <- labels
  }
  if (!is.null(x$group_classes)) {
    x$group_classes <- match(x$group_classes, order)
  }
  if (!is.null(x$effective_group_counts)) {
    x$effective_group_counts <- x$effective_group_counts[order]
    names(x$effective_group_counts) <- labels
  }
  x
}

#' Relabel a covariate fit's profiles and group classes
#'
#' New profile `j` is old profile `profile_order[j]`, and likewise for group
#' classes. Measurement blocks and posteriors are reordered. The membership
#' logits are reparameterized, not merely reordered: they are contrasts against
#' the last profile (or group class), and relabelling may move a different one
#' into that reference position. The full logits (the reference's being zero)
#' are reordered and the new reference's are subtracted. The profile design
#' needs no change: group class `h`'s design is the same matrix whichever
#' fitted class carries that label.
#'
#' @param x A `multilpa_covariates` fit.
#' @param profile_order,group_order Integer permutations.
#' @return The relabelled fit, whose likelihood is unchanged.
#' @noRd
.multilpa_cov_permute <- function(x, profile_order, group_order) {
  stopifnot(inherits(x, "multilpa_covariates"),
            identical(sort(as.integer(profile_order)), seq_len(x$n_profiles)),
            identical(sort(as.integer(group_order)), seq_len(x$n_group_classes)))
  x <- .multilpa_permute_extra(x, profile_order)
  x <- .latents_permute_labelling(x, "profiles", profile_order)
  x <- .latents_permute_labelling(x, "groups", group_order)
  # Constraints name classes by number, as in .multilpa_permute_profiles().
  if (!is.null(x$constraints)) {
    x$constraints <- .latents_permute_constraints(x$constraints, profile_order)
  }
  if (!is.null(x$parameter_constraints)) {
    x$parameter_constraints <- .latents_permute_parameter_constraints(
      x$parameter_constraints, profile_order)
  }
  n_profiles <- x$n_profiles
  n_groups <- x$n_group_classes
  profiles <- paste0("profile_", seq_len(n_profiles))
  reorder_rows <- function(block) {
    if (is.null(block)) return(NULL)
    names_kept <- colnames(block)
    reordered <- block[profile_order, , drop = FALSE]
    dimnames(reordered) <- list(if (!is.null(rownames(block))) profiles, names_kept)
    reordered
  }
  x$means <- reorder_rows(x$means)
  x$variances <- reorder_rows(x$variances)
  x$standard_deviations <- reorder_rows(x$standard_deviations)
  if (!is.null(x$covariances)) {
    x$covariances <- x$covariances[, , profile_order, drop = FALSE]
  }
  if (!is.null(x$loadings)) {
    x$loadings <- x$loadings[, , profile_order, drop = FALSE]
  }
  if (!is.null(x$factor_covariances)) {
    x$factor_covariances <- x$factor_covariances[, , profile_order, drop = FALSE]
  }
  x <- .latents_rotation_permute(x, profile_order)
  if (!is.null(x$response_probabilities)) {
    x$response_probabilities <- lapply(x$response_probabilities, reorder_rows)
  }
  ## Baseline-category logits: complete them with the reference's zeros,
  ## rebase on the new last category, and drop its (zero) column.
  recontrast <- function(coefficients, order) {
    full <- .latents_rebase_logits(cbind(coefficients, 0), order)
    result <- full[, -ncol(full), drop = FALSE]
    dimnames(result) <- dimnames(coefficients)
    result
  }
  beta <- recontrast(x$profile_coefficients, profile_order)
  ## Rows: one intercept per group class, then the slopes, which come once
  ## (shared) or in one block per group class.
  n_slopes <- nrow(beta) - n_groups
  slope_rows <- if (identical(x$profile_slopes %||% "shared", "group_class")) {
    width <- n_slopes / n_groups
    unlist(lapply(group_order, function(h) n_groups + (h - 1L) * width + seq_len(width)))
  } else n_groups + seq_len(n_slopes)
  kept_names <- dimnames(beta)
  beta <- beta[c(group_order, slope_rows), , drop = FALSE]
  dimnames(beta) <- kept_names
  x$profile_coefficients <- beta
  x$group_coefficients <- recontrast(x$group_coefficients, group_order)
  ## Posteriors and assignments follow the labels.
  x$subject_posteriors <- x$subject_posteriors[, profile_order, drop = FALSE]
  x$group_posteriors <- x$group_posteriors[, group_order, drop = FALSE]
  x$subject_profiles <- match(x$subject_profiles, profile_order)
  x$group_classes <- match(x$group_classes, group_order)
  x$effective_profile_counts <- x$effective_profile_counts[profile_order]
  x$effective_group_counts <- x$effective_group_counts[group_order]
  x$gaussian_diagnostics <- .latents_permute_gaussian_diagnostics(x$gaussian_diagnostics,
                                                                  profile_order)
  if (!is.null(x$group_priors)) {
    x$group_priors <- x$group_priors[, group_order, drop = FALSE]
  }
  if (!is.null(x$profile_priors)) {
    x$profile_priors <- lapply(x$profile_priors[group_order], function(prior) {
      prior[, profile_order, drop = FALSE]
    })
  }
  x
}


#' Put one fit's labels on a reference fit's
#'
#' Profiles first, because a group class is described by the profile mixture
#' it carries and that description only means something once the profiles
#' agree. A covariate fit is matched on its posterior shares and relabelled
#' with its logits rebased; any other profile model on its mixing
#' probabilities. The two fits may differ in kind (a covariate fit aligned to
#' the model without covariates), and correlations are compared only when
#' both fits estimate them. Used by the cluster bootstrap, seed sensitivity,
#' multiple-imputation pooling and `align_labels()`.
#'
#' @param fit A fit to relabel.
#' @param reference The fit whose labels it takes.
#' @return A list with the aligned `fit` and the `profile_order` and
#'   `group_order` that aligned it (new label `j` is old label `order[j]`).
#' @noRd
.multilpa_pool_align <- function(fit, reference) {
  covariates <- function(x) inherits(x, "multilpa_covariates")
  # A diagonal fit has no correlations to compare a full one's with.
  shared <- function(x) {
    if (is.null(fit$covariances) || is.null(reference$covariances)) x$covariances <- NULL
    x
  }
  profile_signature <- function(x) {
    share <- if (covariates(x)) colMeans(x$subject_posteriors) else
      colMeans(x$profile_probabilities)
    .latents_measurement_signature(list(shared(x)), list(reference), mixing = share)
  }
  group_signature <- function(x) {
    if (covariates(x)) .multilpa_cov_group_signature(x) else .multilpa_group_signature(x)
  }
  permute <- function(x, profile_order = seq_len(x$n_profiles),
                      group_order = seq_len(x$n_group_classes)) {
    if (covariates(x)) return(.multilpa_cov_permute(x, profile_order, group_order))
    x <- .multilpa_permute_profiles(x, profile_order)
    # One group class has nothing to match, and relabelling it to itself would
    # only rewrite its names.
    if (x$n_group_classes == 1L) x else .multilpa_permute_group_classes(x, group_order)
  }
  # Constraints pin the classes they name: a relabelling that would move a
  # constraint to another class is not a relabelling of the same model, so
  # the best match among those that keep them is taken. Equality sets are
  # compared up to their names (review M3, C7).
  allowed <- if (!is.null(fit$constraints) || !is.null(fit$parameter_constraints)) {
    function(order) {
      .latents_restrictions_preserved_probabilities(fit$constraints, order) &&
        .latents_restrictions_preserved_parameters(fit$parameter_constraints, order)
    }
  }
  profile_order <- .multilpa_match_order(profile_signature(reference), profile_signature(fit),
                                         allowed = allowed)
  given <- fit
  fit <- permute(fit, profile_order)
  if (reference$n_group_classes == 1L) {
    # The estimates under replicate weights move with the classes.
    return(list(fit = .latents_replicates_relabel(given, fit, profile_order, 1L),
                profile_order = profile_order, group_order = 1L))
  }
  group_order <- .multilpa_match_order(group_signature(reference), group_signature(fit))
  fit <- permute(fit, group_order = group_order)
  list(fit = .latents_replicates_relabel(given, fit, profile_order, group_order),
       profile_order = profile_order, group_order = group_order)
}

#' Put a replicate's labels back on the original's
#'
#' @param replicate A fitted model from a resample or another seed.
#' @param reference The original fit.
#' @return The replicate, relabelled to the reference.
#' @noRd
.multilpa_align_labels <- function(replicate, reference) {
  .multilpa_pool_align(replicate, reference)$fit
}

#' Move a fit's replicate estimates with its classes
#'
#' The estimates under each set of replicate weights are kept by coefficient
#' name (`replicates`, and `replicates_unconstrained` on the estimation
#' scale). A coefficient of old profile `order[j]` is a coefficient of new
#' profile `j`, and a logit against the last class is taken against the new
#' last class. The same map applied to the fit's own estimates must give the
#' relabelled fit's estimates: where it does not on the estimation scale (a
#' chart that is no renaming of its coordinates), that scale is dropped and
#' vcov() has the natural scale only; where it does not on the natural scale,
#' the relabelling is refused, since the replicate covariance would subtract
#' one class's estimates from another's.
#' @param old The fit before relabelling.
#' @param new The relabelled fit, its design still `old`'s.
#' @param profile_order,group_order Integer permutations: new label `j` is
#'   old label `order[j]`.
#' @return `new`, the replicate estimates of its design under the new labels.
#' @noRd
.latents_replicates_relabel <- function(old, new, profile_order, group_order) {
  slot <- if (inherits(new[["design"]], "latents_survey_design")) "design" else "survey_design"
  design <- .latents_fit_design(new)
  if (is.null(design$replicates) || !inherits(new, "multilpa") ||
      (identical(as.integer(profile_order), seq_along(profile_order)) &&
         identical(as.integer(group_order), seq_along(group_order)))) {
    return(new)
  }
  token <- function(names, stem, order) {
    found <- regmatches(names, gregexpr(sprintf("\\b%s_[0-9]+\\b", stem), names))
    regmatches(names, gregexpr(sprintf("\\b%s_[0-9]+\\b", stem), names)) <-
      lapply(found, function(labels) {
        sprintf("%s_%d", stem, match(as.integer(sub(".*_", "", labels)), order))
      })
    names
  }
  rename <- function(names) token(token(names, "profile", profile_order),
                                  "group_class", group_order)
  # Logits against the last class: the columns of one family, the last
  # class's zero put back, reordered and taken against the new last class.
  rebase <- function(values, pattern, order) {
    columns <- grep(pattern, colnames(values))
    if (length(columns) == 0L || length(order) < 2L) return(values)
    class_of <- as.integer(sub(pattern, "\\2", colnames(values)[columns]))
    family <- sub(pattern, "\\1#\\3", colnames(values)[columns])
    free <- seq_len(length(order) - 1L)
    for (member in unique(family)) {
      at <- columns[family == member]
      if (!setequal(class_of[family == member], free)) next
      at <- at[base::order(class_of[family == member])]
      moved <- .latents_rebase_logits(cbind(values[, at, drop = FALSE], 0), order)
      values[, at] <- moved[, free, drop = FALSE]
      # Under the old number of the class each column now belongs to, which
      # the renaming below turns into its new one.
      colnames(values)[at] <- sub("#", "", fixed = TRUE, paste0(
        sub("#.*$", "", member), order[free], "#", sub("^.*#", "", member)))
    }
    values
  }
  move <- function(values, logits) {
    if (logits) {
      values <- rebase(values, "^(profile\\.logit\\.profile_)([0-9]+)(\\..*)$", profile_order)
      values <- rebase(values, "^(group\\.logit\\.group_class_)([0-9]+)(.*)$", group_order)
    }
    colnames(values) <- rename(colnames(values))
    values
  }
  agrees <- function(scale, logits) {
    before <- .multilpa_coefficients(old, scale)
    after <- .multilpa_coefficients(new, scale)
    moved <- move(matrix(before, 1L, dimnames = list(NULL, names(before))), logits)
    setequal(colnames(moved), names(after)) && anyDuplicated(colnames(moved)) == 0L &&
      isTRUE(all.equal(unname(moved[1L, names(after)]), unname(after), tolerance = 1e-8))
  }
  if (!agrees("natural", FALSE)) {
    stop(errorCondition(paste(
      "The estimates under the replicate weights of this fit cannot be moved",
      "with its classes, so the relabelled fit would have wrong replicate",
      "standard errors. Refit the model with the classes in the order wanted",
      "(for example with other starting values), or read the standard errors",
      "from the fit as it is."), class = "latents_unsupported_inference", call = NULL))
  }
  replicates <- move(design$replicates, FALSE)
  design$replicates <- replicates[, names(.multilpa_coefficients(new, "natural")), drop = FALSE]
  if (!is.null(design$replicates_unconstrained)) {
    design$replicates_unconstrained <- if (isTRUE(tryCatch(agrees("unconstrained", TRUE),
                                                           error = function(condition) FALSE))) {
      moved <- move(design$replicates_unconstrained, TRUE)
      moved[, intersect(names(.multilpa_coefficients(new, "unconstrained")), colnames(moved)),
            drop = FALSE]
    }
  }
  new[[slot]] <- design
  new
}
