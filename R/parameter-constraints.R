# Fixed and equal means, variances and class proportions.
#
# `constraints` began as a table of response probabilities (R/constraints.R).
# The same table restricts the other parameters of a profile model, as Mplus
# does with `@` and equality labels on means, variances and `[c#k]`, and
# Latent GOLD with `=` restrictions: a `parameter` column says which kind a row
# restricts. A row without it (or with `parameter = "probability"`) is a
# response probability, as before.
#
#   parameter      the row names                     a value is
#   "probability"  class, indicator, category        a probability
#   "mean"         class, continuous indicator       a mean, in the data's units
#   "variance"     class, continuous indicator       a residual variance
#   "proportion"   class                             a class proportion
#
# Means and variances. In the diagonal models (EEI, VVI) the likelihood
# factors over indicators, so a fixed or equal mean or variance has a closed
# conditional maximum and the M-step is an ECM step (Meng and Rubin 1993):
# the means given the current variances, then the variances given the new
# means. An equality set of means is the precision-weighted pooled mean,
#
#   theta = sum_c (S1_c + o_c S0_c) / s_c / sum_c S0_c / s_c,
#
# over its cells c (class and indicator) with posterior-weighted counts S0,
# sums S1 of the centred indicator, centring offset o and current variance s;
# an equality set of variances is the pooled residual sum of squares over the
# pooled count. Under equal variances (EEI) a variance is shared by the
# classes, so a row constrains its indicator's shared variance whatever class
# it names. Every one of these restrictions is linear in the means and the log
# variances, the coordinates inference works in, so the constrained model is
# an affine set there and its standard errors come from the information on it.
#
# Proportions are one simplex, constrained as a response probability's
# categories are: the M-step and the chart of R/constraints.R apply as they
# are, with the class counts in place of the category counts. Mplus's
# `[c#1@0]` in a two-class model (equal proportions) is an equality set of both
# classes.
#
# Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via the
# ECM algorithm: A general framework. Biometrika, 80, 267-278.

#' The kinds of parameter `constraints` can restrict in a profile model
#' @return A character vector.
#' @noRd
.latents_constraint_kinds <- function() c("probability", "mean", "variance", "proportion")

#' Check the outer shape of `constraints` and split it by parameter kind
#'
#' @param constraints The caller's table.
#' @param kinds The parameter kinds the fitting function takes.
#' @return A list with `probability` (the response-probability rows, in the
#'   columns `.latents_constraint_table()` reads, or `NULL`) and `parameters`
#'   (a data frame of `parameter`, `class`, `indicator`, `value`, `equal`, or
#'   `NULL`). Raises `latents_bad_constraints`.
#' @noRd
.latents_split_constraints <- function(constraints, kinds = .latents_constraint_kinds()) {
  if (!is.data.frame(constraints) || nrow(constraints) == 0L) {
    .latents_constraint_error(paste(
      "`constraints` must be a data frame with one row per constrained",
      "parameter: `class`, `indicator`, `category`, and `value` or `equal`;",
      "`parameter` names the kind of a row that is not a response probability."))
  }
  columns <- names(constraints)
  allowed <- c("class", "profile", "parameter", "indicator", "category", "value", "equal")
  unknown <- setdiff(columns, allowed)
  class_column <- intersect(c("class", "profile"), columns)
  if (length(class_column) > 1L || length(unknown) > 0L ||
      !any(c("value", "equal") %in% columns)) {
    .latents_constraint_error(sprintf(paste(
      "`constraints` takes the columns `class` (or `profile`), `parameter`,",
      "`indicator`, `category`, and `value` or `equal`%s."),
      if (length(unknown) > 0L) sprintf("; it also has %s",
        paste(sprintf("`%s`", unknown), collapse = ", ")) else ""))
  }
  parameter <- if ("parameter" %in% columns) as.character(constraints$parameter) else
    rep("probability", nrow(constraints))
  if (anyNA(parameter) || !all(parameter %in% kinds)) {
    bad <- unique(parameter[is.na(parameter) | !parameter %in% kinds])
    .latents_constraint_error(sprintf(
      "`constraints$parameter` has %s; this model's constraints take %s.",
      paste(sprintf("\"%s\"", bad), collapse = ", "),
      paste(sprintf("\"%s\"", kinds), collapse = ", ")))
  }
  value <- if ("value" %in% columns) constraints$value else rep(NA_real_, nrow(constraints))
  equal <- if ("equal" %in% columns) as.character(constraints$equal) else
    rep(NA_character_, nrow(constraints))
  # An equality holds between parameters of one kind.
  labelled <- !is.na(equal)
  mixed <- vapply(split(parameter[labelled], equal[labelled]),
                  function(kind) length(unique(kind)) > 1L, logical(1))
  if (any(mixed)) {
    .latents_constraint_error(sprintf(paste(
      "An equality set holds parameters of one kind; %s mixes kinds."),
      paste(sprintf("\"%s\"", names(mixed)[mixed]), collapse = ", ")))
  }
  probability <- parameter == "probability"
  probability_rows <- if (any(probability)) {
    rows <- constraints[probability, setdiff(columns, "parameter"), drop = FALSE]
    rownames(rows) <- NULL
    rows
  }
  parameter_rows <- if (any(!probability)) {
    if (length(class_column) == 0L) {
      .latents_constraint_error("`constraints` needs a `class` (or `profile`) column.")
    }
    rows <- data.frame(
      parameter = parameter[!probability],
      class = constraints[[class_column]][!probability],
      indicator = if ("indicator" %in% columns)
        as.character(constraints$indicator[!probability]) else NA_character_,
      category = if ("category" %in% columns)
        as.character(constraints$category[!probability]) else NA_character_,
      value = value[!probability], equal = equal[!probability],
      stringsAsFactors = FALSE)
    if (any(!is.na(rows$category))) {
      .latents_constraint_error(paste(
        "`constraints$category` belongs to response probabilities; leave it",
        "`NA` in a row of another parameter."))
    }
    rows$category <- NULL
    rows
  }
  list(probability = probability_rows, parameters = parameter_rows)
}

#' Validate and compile constraints on means, variances and proportions
#'
#' @param table The parameter rows of `.latents_split_constraints()`.
#' @param n_profiles Number of classes.
#' @param continuous The continuous indicators, in fitted order.
#' @param variance_model `"varying"` or `"equal"`.
#' @param min_variance The fit's lower bound on a variance.
#' @return A list: `table` (the normalized rows), `means` and `variances`
#'   (each `NULL` or a list of `coordinate`, `group`, and `groups`, a data
#'   frame of `group`, `fixed`, `value`), `proportions` (`NULL` or the cells of
#'   the class simplex, with `n_free` and `determined`), `reduction`
#'   (parameters removed), the dimensions, and `centers` (set by the fit).
#'   Raises `latents_bad_constraints`.
#' @noRd
.latents_compile_parameter_constraints <- function(table, n_profiles, continuous,
                                                   variance_model, min_variance) {
  table <- .latents_parameter_table(table, n_profiles, continuous)
  n_indicators <- length(continuous)
  item <- match(table$indicator, continuous)
  shared <- identical(variance_model, "equal")
  coordinate <- ifelse(table$parameter == "proportion", table$class,
    ifelse(table$parameter == "variance" & shared, item,
           (table$class - 1L) * n_indicators + item))
  kind_groups <- function(kind, n_coordinates, lower = -Inf, what) {
    rows <- table$parameter == kind
    if (!any(rows)) return(NULL)
    .latents_parameter_groups(coordinate[rows], table$value[rows], table$equal[rows],
                              n_coordinates, lower, what)
  }
  means <- kind_groups("mean", n_profiles * n_indicators, what = "mean")
  variances <- kind_groups("variance",
                           if (shared) n_indicators else n_profiles * n_indicators,
                           lower = min_variance, what = "variance")
  proportions <- if (any(table$parameter == "proportion")) {
    .latents_proportion_cells(table[table$parameter == "proportion", , drop = FALSE],
                              n_profiles)
  }
  reduction <- function(part) {
    if (is.null(part)) return(0L)
    sizes <- tabulate(part$group, nrow(part$groups))
    as.integer(sum(ifelse(part$groups$fixed, sizes, sizes - 1L)))
  }
  list(table = table, means = means, variances = variances, proportions = proportions,
       reduction = reduction(means) + reduction(variances) +
         if (is.null(proportions)) 0L else as.integer(n_profiles - 1L - proportions$n_free),
       n_profiles = as.integer(n_profiles), continuous = continuous,
       variance_model = variance_model, min_variance = min_variance,
       centers = rep(0, n_indicators))
}

#' Check the parameter rows of `constraints`
#' @inheritParams .latents_compile_parameter_constraints
#' @return The rows with `class` integer and `value` numeric.
#' @noRd
.latents_parameter_table <- function(table, n_profiles, continuous) {
  class <- table$class
  if (!is.numeric(class) || anyNA(class) || any(class != floor(class)) ||
      any(class < 1) || any(class > n_profiles)) {
    .latents_constraint_error(sprintf(
      "`constraints$class` must hold class numbers between 1 and %d.", n_profiles))
  }
  measured <- table$parameter %in% c("mean", "variance")
  bad <- measured & (is.na(table$indicator) | !table$indicator %in% continuous)
  if (any(bad)) {
    .latents_constraint_error(sprintf(paste(
      "A mean or variance row names a continuous indicator of the model; %s",
      "%s not one."), paste(sprintf("`%s`", unique(table$indicator[bad])), collapse = ", "),
      if (length(unique(table$indicator[bad])) == 1L) "is" else "are"))
  }
  if (any(!measured & !is.na(table$indicator))) {
    .latents_constraint_error(
      "A class proportion belongs to no indicator; leave `indicator` `NA` in its row.")
  }
  if (!is.numeric(table$value) && !all(is.na(table$value))) {
    .latents_constraint_error("`constraints$value` must be numeric, `NA` for an equality.")
  }
  value <- as.numeric(table$value)
  both <- !is.na(value) & !is.na(table$equal)
  neither <- is.na(value) & is.na(table$equal)
  if (any(both | neither)) {
    .latents_constraint_error(paste(
      "Each row of `constraints` either fixes a parameter (`value`) or puts it",
      "in an equality set (`equal`), not both or neither."))
  }
  if (any(!is.finite(value[!is.na(value)]))) {
    .latents_constraint_error("A fixed value must be a finite number.")
  }
  key <- paste(table$parameter, class, table$indicator, sep = "\r")
  if (anyDuplicated(key)) {
    at <- which(duplicated(key))[[1L]]
    .latents_constraint_error(sprintf(paste(
      "`constraints` names the same %s more than once (class %s%s); each",
      "parameter is fixed or in one set."), table$parameter[[at]], class[[at]],
      if (is.na(table$indicator[[at]])) "" else sprintf(", `%s`", table$indicator[[at]])))
  }
  sizes <- table(table$equal[!is.na(table$equal)])
  if (any(sizes < 2L)) {
    .latents_constraint_error(sprintf(
      "An equality set needs at least two members; %s %s one.",
      paste(sprintf("\"%s\"", names(sizes)[sizes < 2L]), collapse = ", "),
      if (sum(sizes < 2L) == 1L) "has" else "have"))
  }
  data.frame(parameter = table$parameter, class = as.integer(class),
             indicator = table$indicator, value = value, equal = table$equal,
             stringsAsFactors = FALSE)
}

#' Group the constrained coordinates of one kind of parameter
#'
#' Coordinates named in one equality set are equal, and sets that share a
#' coordinate (two classes' shared variance under EEI) are merged; a group
#' with a fixed member is fixed at its value.
#' @param coordinate The coordinate each row names.
#' @param value,equal The rows' fixed values and set labels.
#' @param n_coordinates How many coordinates the kind has.
#' @param lower The smallest admissible fixed value.
#' @param what The kind's name, for messages.
#' @return A list of `coordinate` (the constrained coordinates), `group` (the
#'   group of each) and `groups` (a data frame of `group`, `fixed`, `value`).
#' @noRd
.latents_parameter_groups <- function(coordinate, value, equal, n_coordinates,
                                      lower, what) {
  fixed <- !is.na(value)
  if (any(value[fixed] < lower)) {
    .latents_constraint_error(sprintf(
      "A fixed %s must be at least %g (`min_variance`).", what, lower))
  }
  coordinates <- sort(unique(coordinate))
  at <- match(coordinate, coordinates)
  labels <- unique(equal[!fixed])
  # Coordinates are linked when they share a set; the groups are the
  # transitive closure of that link.
  membership <- matrix(0, length(coordinates), max(1L, length(labels)))
  if (length(labels) > 0L) {
    membership[cbind(at[!fixed], match(equal[!fixed], labels))] <- 1
  }
  reach <- (tcrossprod(membership) + diag(length(coordinates))) > 0
  # Each squaring doubles the path lengths covered: within log2(n) steps.
  repeat {
    wider <- (reach %*% reach) > 0
    if (identical(wider, reach)) break
    reach <- wider
  }
  group <- match(max.col(reach, ties.method = "first"),
                 unique(max.col(reach, ties.method = "first")))
  # A set whose members all map to one coordinate restricts nothing.
  linked <- vapply(labels, function(label) {
    length(unique(at[!fixed & equal %in% label])) > 1L
  }, logical(1))
  if (any(!linked)) {
    .latents_constraint_error(sprintf(paste(
      "The equality set %s names one %s only (under equal variances a",
      "variance is shared by every class), so it restricts nothing."),
      paste(sprintf("\"%s\"", labels[!linked]), collapse = ", "), what))
  }
  n_groups <- max(group)
  group_value <- vapply(seq_len(n_groups), function(g) {
    values <- unique(value[fixed & group[at] == g])
    if (length(values) > 1L) {
      .latents_constraint_error(sprintf(paste(
        "The constraints contradict each other: one %s (or an equality set",
        "of them) is fixed at %s."), what, paste(values, collapse = " and ")))
    }
    if (length(values) == 0L) NA_real_ else values
  }, numeric(1))
  list(coordinate = coordinates, group = group,
       groups = data.frame(group = seq_len(n_groups), fixed = !is.na(group_value),
                           value = group_value))
}

#' The class proportions' simplex, with its constraints
#' @param table The proportion rows.
#' @param n_profiles Number of classes.
#' @return The cells (as `.latents_constraint_cells()` lays them out, one
#'   simplex) with `n_free` and `determined`.
#' @noRd
.latents_proportion_cells <- function(table, n_profiles) {
  fixed <- !is.na(table$value)
  if (any(table$value[fixed] <= 0 | table$value[fixed] >= 1)) {
    .latents_constraint_error("A fixed class proportion must lie strictly between zero and one.")
  }
  cells <- data.frame(simplex = 1L, class = seq_len(n_profiles), item = NA_integer_,
                      category = seq_len(n_profiles),
                      last = seq_len(n_profiles) == n_profiles,
                      role = "free", value = NA_real_, set = NA_integer_,
                      stringsAsFactors = FALSE)
  sets <- unique(table$equal[!fixed])
  cells$role[table$class] <- ifelse(fixed, "fixed", "equal")
  cells$value[table$class] <- table$value
  cells$set[table$class] <- match(table$equal, sets)
  system <- .latents_constraint_system(cells)
  rank <- qr(system$A)$rank
  if (qr(cbind(system$A, system$b))$rank > rank) {
    .latents_constraint_error(paste(
      "The constraints on the class proportions contradict each other: no",
      "proportions summing to one satisfy them."))
  }
  centre <- tryCatch(.latents_solve_component(rep(1, n_profiles), cells, 0),
                     latents_bad_constraints = function(condition) NULL)
  if (is.null(centre) || any(centre <= 0) ||
      max(abs(system$A %*% centre - system$b)) > 1e-8) {
    .latents_constraint_error(paste(
      "The constraints on the class proportions leave no admissible",
      "proportions: every class must keep a positive share."))
  }
  basis <- .latents_constraint_basis(cells, system$A)
  list(cells = cells, n_free = ncol(basis$N), determined = rowSums(abs(basis$N)) == 0)
}

#' The constrained means and variances of the diagonal models (an ECM step)
#'
#' @param x The centred continuous indicators (`NA` where missing).
#' @param posteriors Observations-by-classes posterior weights.
#' @param previous_variances The current variances (classes by indicators).
#' @param compiled From `.latents_compile_parameter_constraints()`.
#' @param min_variance Lower bound on every free variance.
#' @param previous_means The current means (classes by indicators, centred),
#'   kept where no posterior weight reaches a cell; `NULL` for none.
#' @return A list of `means` and `variances`, classes by indicators, in the
#'   centred units of `x`. A mean, a variance or an equality group no
#'   posterior weight reaches (under FIML, a class that observes none of an
#'   indicator's values) keeps its current value rather than becoming 0/0.
#' @noRd
.latents_constrained_gaussian <- function(x, posteriors, previous_variances,
                                          compiled, min_variance,
                                          previous_means = NULL) {
  observed <- !is.na(x)
  filled <- x
  filled[!observed] <- 0
  n_classes <- ncol(posteriors)
  n_indicators <- ncol(x)
  counts <- crossprod(posteriors, observed * 1)
  sums <- crossprod(posteriors, filled)
  reached <- counts > 0
  previous_means <- previous_means %||% matrix(0, n_classes, n_indicators)
  means <- ifelse(reached, sums / ifelse(reached, counts, 1), previous_means)
  centers <- compiled$centers
  cell <- function(coordinate) {
    cbind((coordinate - 1L) %/% n_indicators + 1L, (coordinate - 1L) %% n_indicators + 1L)
  }
  if (!is.null(compiled$means)) {
    part <- compiled$means
    at <- cell(part$coordinate)
    offset <- centers[at[, 2L]]
    precision <- counts[at] / previous_variances[at]
    group_precision <- as.vector(rowsum(precision, part$group, reorder = TRUE))
    pooled <- as.vector(rowsum((sums[at] + offset * counts[at]) / previous_variances[at],
                               part$group, reorder = TRUE)) /
      ifelse(group_precision > 0, group_precision, 1)
    # A free group no weight reaches keeps its current level (its members
    # are equal, so the first one's).
    current <- (previous_means[at] + offset)[match(seq_len(nrow(part$groups)), part$group)]
    pooled <- ifelse(group_precision > 0, pooled, current)
    level <- ifelse(part$groups$fixed, part$groups$value, pooled)
    means[at] <- level[part$group] - offset
  }
  squares <- t(matrix(vapply(seq_len(n_classes), function(k) {
    colSums(posteriors[, k] * (filled - rep(means[k, ], each = nrow(x)))^2 * observed)
  }, numeric(n_indicators)), n_indicators, n_classes))
  shared <- identical(compiled$variance_model, "equal")
  coordinate_squares <- if (shared) colSums(squares) else as.vector(t(squares))
  coordinate_counts <- if (shared) colSums(counts) else as.vector(t(counts))
  current_spread <- if (shared) previous_variances[1L, ] else as.vector(t(previous_variances))
  spread <- ifelse(coordinate_counts > 0,
                   pmax(coordinate_squares / ifelse(coordinate_counts > 0, coordinate_counts, 1),
                        min_variance),
                   current_spread)
  if (!is.null(compiled$variances)) {
    part <- compiled$variances
    group_counts <- as.vector(rowsum(coordinate_counts[part$coordinate], part$group,
                                     reorder = TRUE))
    pooled <- pmax(as.vector(rowsum(coordinate_squares[part$coordinate], part$group,
                                    reorder = TRUE)) /
                     ifelse(group_counts > 0, group_counts, 1), min_variance)
    current <- current_spread[part$coordinate][match(seq_len(nrow(part$groups)), part$group)]
    pooled <- ifelse(group_counts > 0, pooled, current)
    spread[part$coordinate] <- ifelse(part$groups$fixed, part$groups$value,
                                      pooled)[part$group]
  }
  variances <- if (shared) matrix(spread, n_classes, n_indicators, byrow = TRUE) else
    matrix(spread, n_classes, n_indicators, byrow = TRUE)
  list(means = means, variances = variances)
}

#' Is an estimated variance at its lower bound?
#'
#' A variance `constraints` fix is a constant of the model, not an estimate on
#' its boundary, even when it is fixed at `min_variance`: it neither blocks
#' inference for the free parameters nor excludes a start. The other
#' variances are judged as `.multilpa_covariance_boundary()` judges them.
#' Parameter constraints are taken in the diagonal models only.
#' @param parameters A parameter list.
#' @param min_variance The fit's lower bound on a variance.
#' @param compiled From `.latents_compile_parameter_constraints()`, or `NULL`.
#' @return A single logical.
#' @noRd
.latents_variance_boundary <- function(parameters, min_variance, compiled = NULL) {
  part <- compiled$variances
  if (is.null(part) || !is.null(parameters$covariances) || !any(part$groups$fixed)) {
    return(.multilpa_covariance_boundary(parameters, min_variance))
  }
  variances <- parameters$variances
  n_indicators <- ncol(variances)
  fixed <- part$coordinate[part$groups$fixed[part$group]]
  held <- matrix(FALSE, nrow(variances), n_indicators)
  if (identical(compiled$variance_model, "equal")) {
    held[, fixed] <- TRUE
  } else {
    held[cbind((fixed - 1L) %/% n_indicators + 1L, (fixed - 1L) %% n_indicators + 1L)] <- TRUE
  }
  any(variances[!held] <= min_variance * (1 + 1e-8))
}

#' The constrained class proportions
#' @param counts The posterior class counts.
#' @param compiled From `.latents_compile_parameter_constraints()`.
#' @return The proportions.
#' @noRd
.latents_constrained_proportions <- function(counts, compiled) {
  .latents_solve_component(counts, compiled$proportions$cells, 0)
}

#' Put a start on the constraints of means, variances and proportions
#'
#' Fixed parameters take their values and an equality set the average of its
#' members, so that EM starts on the constrained set.
#' @param initial A start's parameters (means centred by `compiled$centers`).
#' @param compiled From `.latents_compile_parameter_constraints()`, or `NULL`.
#' @return `initial`, on the constraints.
#' @noRd
.latents_constrain_parameter_start <- function(initial, compiled) {
  if (is.null(compiled)) return(initial)
  n_indicators <- length(compiled$continuous)
  place <- function(values, part, offset) {
    level <- as.vector(rowsum(values[part$coordinate] + offset, part$group, reorder = TRUE)) /
      tabulate(part$group, nrow(part$groups))
    values[part$coordinate] <- ifelse(part$groups$fixed, part$groups$value, level)[part$group] -
      offset
    values
  }
  if (!is.null(compiled$means)) {
    flat <- as.vector(t(initial$means))
    offset <- compiled$centers[(compiled$means$coordinate - 1L) %% n_indicators + 1L]
    initial$means <- matrix(place(flat, compiled$means, offset), nrow(initial$means),
                            byrow = TRUE)
  }
  if (!is.null(compiled$variances)) {
    shared <- identical(compiled$variance_model, "equal")
    flat <- if (shared) initial$variances[1L, ] else as.vector(t(initial$variances))
    flat <- place(flat, compiled$variances, 0)
    initial$variances <- matrix(flat, nrow(initial$variances), n_indicators,
                                byrow = TRUE)
  }
  if (!is.null(compiled$proportions)) {
    initial$profile_probabilities[1L, ] <- .latents_constrained_proportions(
      initial$profile_probabilities[1L, ], compiled)
  }
  initial
}

#' The chart Wald inference uses for constrained means, variances and proportions
#'
#' Means and log variances: the constrained set is affine in them, so a free
#' equality group is one coordinate that moves all its members together, and
#' a fixed group none. Proportions: the simplex chart of R/constraints.R.
#' @param x A fitted `multilpa` model with `parameter_constraints`.
#' @param centers The centring of the indicators the likelihood is evaluated
#'   on (`NULL`: none).
#' @return The chart, as `.latents_constraint_chart()` describes it, or `NULL`.
#' @noRd
.latents_parameter_chart <- function(x, centers = NULL) {
  compiled <- x$parameter_constraints
  if (is.null(compiled)) return(NULL)
  n_indicators <- length(compiled$continuous)
  n_means <- x$n_profiles * n_indicators
  natural_names <- names(.multilpa_coefficients(x, "natural"))
  centers <- centers %||% rep(0, n_indicators)
  linear <- NULL
  parts <- list(mean = compiled$means, variance = compiled$variances)
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) > 0L) {
    kinds <- rep(names(parts), vapply(parts, function(part) length(part$coordinate),
                                      integer(1)))
    positions <- unlist(lapply(names(parts), function(kind) {
      parts[[kind]]$coordinate + if (identical(kind, "variance")) n_means else 0L
    }), use.names = FALSE)
    # Groups numbered across the kinds; only the free ones are coordinates.
    offsets <- cumsum(c(0L, vapply(parts, function(part) nrow(part$groups), integer(1))))
    group <- unlist(lapply(seq_along(parts), function(i) parts[[i]]$group + offsets[[i]]),
                    use.names = FALSE)
    free_group <- unlist(lapply(parts, function(part) !part$groups$fixed), use.names = FALSE)
    columns <- which(free_group)
    directions <- matrix(0, length(positions), length(columns))
    member <- group %in% columns
    directions[cbind(which(member), match(group[member], columns))] <- 1
    natural_values <- .multilpa_coefficients(x, "natural")[positions]
    base <- unname(.multilpa_coefficients(x, "unconstrained")[positions])
    is_mean <- kinds == "mean"
    base[is_mean] <- base[is_mean] - centers[(positions[is_mean] - 1L) %% n_indicators + 1L]
    first <- match(columns, group)
    # A mean moves on its indicator's spread; a log variance is unit free.
    spread <- as.vector(t(x$variances))
    scale <- ifelse(kinds[first] == "mean", sqrt(spread[positions[first]]), 1)
    derivative <- ifelse(is_mean, 1, unname(natural_values))
    linear <- list(
      width = length(columns), natural = positions, logit = positions,
      estimated = rowSums(directions) > 0, names = natural_names[positions[first]],
      scale = scale, bound = integer(), n_free = length(columns),
      logits = function(phi) base + as.vector(directions %*% phi),
      jacobian = function(phi) directions,
      natural_jacobian = function(rows) {
        result <- matrix(0, length(rows), ncol(directions))
        at <- match(rows, positions)
        known <- !is.na(at)
        result[known, ] <- directions[at[known], , drop = FALSE] * derivative[at[known]]
        result
      })
  }
  simplex <- NULL
  if (!is.null(compiled$proportions)) {
    natural_widths <- .multilpa_coordinate_widths(x, "natural")
    free_widths <- .multilpa_coordinate_widths(x, "unconstrained")
    before <- c("means", "variances", "response_probabilities", "extra")
    n_classes <- x$n_profiles
    natural <- as.integer(sum(natural_widths[before]) + seq_len(n_classes))
    logit <- as.integer(sum(free_widths[before]) + seq_len(n_classes - 1L))
    simplex <- .latents_simplex_chart(
      compiled$proportions$cells, x$profile_probabilities[1L, ],
      list(natural = natural, logit = logit, logit_cells = seq_len(n_classes - 1L)),
      natural_names[natural])
  }
  .latents_combine_charts(list(linear, simplex))
}

#' Stack the charts of several kinds of constrained parameter
#' @param charts A list of charts (`NULL` entries ignored).
#' @return One chart over all their coordinates, or `NULL`.
#' @noRd
.latents_combine_charts <- function(charts) {
  charts <- Filter(Negate(is.null), charts)
  if (length(charts) == 0L) return(NULL)
  if (length(charts) == 1L) return(charts[[1L]])
  widths <- vapply(charts, function(chart) as.integer(chart$width), integer(1))
  phi_of <- split(seq_len(sum(widths)), rep(seq_along(charts), widths))
  phi_at <- function(i) phi_of[[as.character(i)]] %||% integer()
  pick <- function(field) unlist(lapply(charts, `[[`, field), use.names = FALSE)
  list(
    width = sum(widths), natural = pick("natural"), logit = pick("logit"),
    estimated = pick("estimated"), names = pick("names"), scale = pick("scale"),
    bound = pick("bound"), n_free = sum(pick("n_free")),
    logits = function(phi) {
      unlist(lapply(seq_along(charts), function(i) charts[[i]]$logits(phi[phi_at(i)])),
             use.names = FALSE)
    },
    jacobian = function(phi) {
      blocks <- lapply(seq_along(charts), function(i) charts[[i]]$jacobian(phi[phi_at(i)]))
      result <- matrix(0, sum(vapply(blocks, nrow, integer(1))), sum(widths))
      rows <- cumsum(c(0L, vapply(blocks, nrow, integer(1))))
      invisible(lapply(seq_along(blocks), function(i) {
        if (widths[[i]] > 0L && nrow(blocks[[i]]) > 0L) {
          result[rows[[i]] + seq_len(nrow(blocks[[i]])), phi_at(i)] <<- blocks[[i]]
        }
      }))
      result
    },
    natural_jacobian = function(rows) {
      do.call(cbind, lapply(charts, function(chart) chart$natural_jacobian(rows)))
    })
}

#' Every constraint chart of a fit: response probabilities and parameters
#' @param x A fitted `multilpa` model.
#' @param floor As for `.latents_constraint_chart()`.
#' @param centers As for `.latents_parameter_chart()`.
#' @return The combined chart, or `NULL` for a fit without constraints.
#' @noRd
.latents_fit_chart <- function(x, floor = NULL, centers = NULL) {
  .latents_combine_charts(list(
    if (!is.null(x$constraints)) .latents_constraint_chart(x, floor),
    .latents_parameter_chart(x, centers)))
}

#' Natural coefficients that constraints fix or determine
#' @param x A fitted `multilpa` model.
#' @return Integer positions in `.multilpa_coefficients(x, "natural")`.
#' @noRd
.latents_constraint_held_natural <- function(x) {
  chart <- .latents_fit_chart(x)
  if (is.null(chart)) integer() else as.integer(chart$natural[!chart$estimated])
}

#' Print a fit's count of fixed and equal parameters
#' @param x A fitted model.
#' @return `x`, invisibly; prints one line when `x` has constraints.
#' @noRd
.latents_print_constraints <- function(x) {
  if (!.latents_has_constraints(x)) return(invisible(x))
  table <- .latents_constraints_input(x)
  n_sets <- length(unique(stats::na.omit(table$equal)))
  cat(sprintf(paste("Constrained parameters: %d fixed, %d held equal",
                    "in %d set%s; get_results(x, \"constraints\")\n"),
              sum(!is.na(table$value)), sum(!is.na(table$equal)), n_sets,
              if (n_sets == 1L) "" else "s"))
  invisible(x)
}

#' Is a fit constrained by `constraints` of any kind?
#' @param x A fitted model.
#' @return A single logical.
#' @noRd
.latents_has_constraints <- function(x) {
  !is.null(x$constraints) || !is.null(x$parameter_constraints)
}

#' The `constraints` table a fit was made with, every kind in one table
#'
#' The table a refit passes back as `constraints`.
#' @param x A fitted model.
#' @return A data frame of `parameter`, `class`, `indicator`, `category`,
#'   `value`, `equal`, or `NULL`.
#' @noRd
.latents_constraints_input <- function(x) {
  probability <- x$constraints$table
  parameters <- x$parameter_constraints$table
  rows <- list(
    if (!is.null(probability))
      data.frame(parameter = "probability", probability, stringsAsFactors = FALSE),
    if (!is.null(parameters))
      data.frame(parameters[c("parameter", "class", "indicator")],
                 category = NA_character_, parameters[c("value", "equal")],
                 stringsAsFactors = FALSE))
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(NULL)
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

#' The constraints of a fit as a tidy table, every kind
#' @param x A fitted `multilpa` model with `constraints`.
#' @return One row per constrained parameter: `profile`, `parameter`,
#'   `indicator`, `category`, `constraint` (`"fixed"` or `"equal"`), `set`,
#'   `value` and `estimate`.
#' @noRd
.latents_constraints_frame <- function(x) {
  probability <- if (!is.null(x$constraints)) {
    frame <- .latents_constraint_frame(x)
    data.frame(frame[c("profile")], parameter = "probability",
               frame[c("indicator", "category", "constraint", "set", "value")],
               estimate = frame$probability, stringsAsFactors = FALSE)
  }
  parameters <- if (!is.null(x$parameter_constraints)) {
    table <- x$parameter_constraints$table
    # By position: a covariate fit's blocks carry no dimnames.
    column <- match(table$indicator, x$parameter_constraints$continuous)
    estimate <- mapply(function(kind, class, column) {
      switch(kind,
             mean = x$means[class, column],
             variance = x$variances[class, column],
             proportion = x$profile_probabilities[1L, class])
    }, table$parameter, table$class, column)
    data.frame(profile = table$class, parameter = table$parameter,
               indicator = table$indicator, category = NA_character_,
               constraint = ifelse(is.na(table$value), "equal", "fixed"),
               set = table$equal, value = table$value, estimate = unname(estimate),
               stringsAsFactors = FALSE)
  }
  result <- rbind(probability, parameters)
  rownames(result) <- NULL
  result
}

#' Move a fit's parameter constraints with its classes
#' @param compiled The fit's `parameter_constraints`, or `NULL`.
#' @param order New class `j` is old class `order[j]`.
#' @return The constraints compiled again under the new numbering.
#' @noRd
.latents_permute_parameter_constraints <- function(compiled, order) {
  if (is.null(compiled)) return(NULL)
  table <- compiled$table
  table$class <- match(table$class, order)
  result <- .latents_compile_parameter_constraints(
    table, compiled$n_profiles, compiled$continuous, compiled$variance_model,
    compiled$min_variance)
  result$centers <- compiled$centers
  result
}

#' Does a relabelling of the classes leave the parameter constraints as they are?
#' @param compiled A fit's `parameter_constraints`, or `NULL`.
#' @param order New class `j` is old class `order[j]`.
#' @return A single logical; `TRUE` without them.
#' @noRd
.latents_parameter_constraints_preserved <- function(compiled, order) {
  if (is.null(compiled)) return(TRUE)
  table <- compiled$table
  # Under equal variances a variance row names its indicator, not its class.
  shared <- identical(compiled$variance_model, "equal") & table$parameter == "variance"
  key <- function(class) {
    sort(paste(table$parameter, ifelse(shared, 0L, class), table$indicator, table$value,
               table$equal, sep = "\r"))
  }
  identical(key(match(table$class, order)), key(table$class))
}

#' Is one fit's set of parameter constraints a restriction of another's?
#'
#' Both fits' restrictions are written as linear systems in the same
#' coordinates (means, log variances of every class, proportions); the
#' second's must follow from the first's. Under equal variances (EEI) a
#' variance is shared by the classes: its coordinate stands for every class's
#' variance of that indicator, and the structure's own equalities join the
#' system, so an EEI fit with a fixed mean is a restriction of a VVI fit
#' with the same fixed mean.
#' @param null,alternative Fitted models.
#' @return `NULL` when nested, otherwise the reason as one phrase.
#' @noRd
.latents_parameter_constraints_nested <- function(null, alternative) {
  second <- alternative$parameter_constraints
  if (is.null(second)) return(NULL)
  first <- null$parameter_constraints
  if (is.null(first)) {
    return("the second constrains means, variances or proportions the first leaves free")
  }
  if (!identical(first$n_profiles, second$n_profiles) ||
      !identical(first$continuous, second$continuous)) {
    return("the two fits constrain different models")
  }
  n_indicators <- length(first$continuous)
  n_profiles <- first$n_profiles
  n_means <- n_profiles * n_indicators
  width <- 2L * n_means + n_profiles
  unit <- function(position) as.numeric(seq_len(width) == position)
  system <- function(compiled) {
    shared <- identical(compiled$variance_model, "equal")
    # Each constrained coordinate as the class cells it stands for.
    expand <- function(part, offset, spread) {
      if (is.null(part)) return(NULL)
      classes <- if (spread) seq_len(n_profiles) else 1L
      cells <- if (spread) {
        as.vector(outer((classes - 1L) * n_indicators, part$coordinate, "+"))
      } else part$coordinate
      group <- if (spread) rep(part$group, each = n_profiles) else part$group
      data.frame(position = offset + cells, group = group,
                 fixed = part$groups$fixed[group], value = part$groups$value[group])
    }
    linear <- function(entries, transform) {
      if (is.null(entries)) return(NULL)
      fixing <- lapply(which(entries$fixed), function(i) {
        c(unit(entries$position[[i]]), transform(entries$value[[i]]))
      })
      first_of <- match(entries$group, entries$group)
      equal <- lapply(which(!entries$fixed & seq_along(first_of) != first_of), function(i) {
        c(unit(entries$position[[i]]) - unit(entries$position[[first_of[[i]]]]), 0)
      })
      c(fixing, equal)
    }
    rows <- c(linear(expand(compiled$means, 0L, FALSE), identity),
              linear(expand(compiled$variances, n_means, shared), log))
    # The equal-variance structure: every class's variance of an indicator
    # is the first class's.
    if (shared && n_profiles > 1L) {
      rows <- c(rows, lapply(seq_len(n_indicators * (n_profiles - 1L)), function(i) {
        indicator <- (i - 1L) %% n_indicators + 1L
        class <- (i - 1L) %/% n_indicators + 2L
        c(unit(n_means + (class - 1L) * n_indicators + indicator) -
            unit(n_means + indicator), 0)
      }))
    }
    if (!is.null(compiled$proportions)) {
      proportion <- .latents_constraint_system(compiled$proportions$cells)
      rows <- c(rows, lapply(seq_len(nrow(proportion$A)), function(i) {
        c(numeric(2L * n_means), proportion$A[i, ], proportion$b[[i]])
      }))
    }
    if (length(rows) == 0L) matrix(0, 0L, width + 1L) else do.call(rbind, rows)
  }
  a <- system(first)
  b <- system(second)
  rank <- qr(a[, seq_len(width), drop = FALSE])$rank
  if (qr(rbind(a, b)[, seq_len(width), drop = FALSE])$rank > rank ||
      qr(rbind(a, b))$rank > qr(a)$rank) {
    return("a constraint of the second does not hold in the first")
  }
  NULL
}
