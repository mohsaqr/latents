# Fixed and equal regression coefficients in mixture_regression().
#
# The `constraints` table lca() and lpa() take (R/constraints.R,
# R/parameter-constraints.R) also restricts the coefficients of a mixture of
# regressions: rows with `parameter = "coefficient"`, a `class` and a `term`
# (a column of the regression design: "(Intercept)", a predictor, a factor
# level), fixed at a `value` or held equal to the other members of an `equal`
# set. Mplus writes these as `@` and equality labels in a class-specific
# MODEL (User's Guide example 7.25: a class whose count intercept is fixed at
# -15 and slopes at 0, so the class yields only zeros), Latent GOLD as `=`
# and `~~` restrictions. A coefficient every class shares (`common`) is named
# with `class = NA`.
#
# Every restriction is linear in the packed coefficients theta =
# (vec(beta), common): a coefficient equals a number, or two coefficients are
# equal. The constrained set is therefore affine, theta = theta0 + N psi, with
# one free coordinate psi per unrestricted coefficient and per free equality
# set, and none for a fixed one. The regression M-step is Newton's method in
# psi (gradient N'g, information N'IN; the posterior-weighted objective stays
# concave there), the parameter count is that of psi, and the standard errors
# come from the information in psi, mapped back as N V N' (a fixed
# coefficient has no error, the members of a set share one).

#' Validate coefficient constraints and compile them for a regression fit
#'
#' @param constraints The caller's table.
#' @param spec The regression specification (`x`, `z`, `n_classes`).
#' @return A list: `table` (the normalized rows: `class`, `term`, `value`,
#'   `equal`), `basis` (the regression coordinates by free coordinates,
#'   `N`), `offset` (`theta0`: the fixed values, zero elsewhere), `held`
#'   (one flag per regression coordinate: fixed), `free_names` (one label per
#'   free coordinate), `reduction` (parameters removed) and `n_regression`.
#'   Raises `latents_bad_constraints`.
#' @noRd
.mixture_compile_constraints <- function(constraints, spec) {
  if (!is.data.frame(constraints) || nrow(constraints) == 0L) {
    .latents_constraint_error(paste(
      "`constraints` must be a data frame with one row per constrained",
      "coefficient: `class`, `term`, and `value` or `equal`."))
  }
  columns <- names(constraints)
  allowed <- c("parameter", "class", "profile", "term", "value", "equal")
  unknown <- setdiff(columns, allowed)
  class_column <- intersect(c("class", "profile"), columns)
  if (length(unknown) > 0L || length(class_column) != 1L || !"term" %in% columns ||
      !any(c("value", "equal") %in% columns)) {
    .latents_constraint_error(sprintf(paste(
      "A mixture regression's `constraints` takes the columns `parameter`",
      "(\"coefficient\"), `class`, `term`, and `value` or `equal`%s."),
      if (length(unknown) > 0L) sprintf("; it also has %s",
        paste(sprintf("`%s`", unknown), collapse = ", ")) else ""))
  }
  parameter <- if ("parameter" %in% columns) as.character(constraints$parameter) else
    rep("coefficient", nrow(constraints))
  if (anyNA(parameter) || !all(parameter == "coefficient")) {
    bad <- unique(parameter[is.na(parameter) | parameter != "coefficient"])
    .latents_constraint_error(sprintf(paste(
      "`constraints$parameter` has %s; a mixture regression's constraints",
      "restrict its regression coefficients (\"coefficient\")."),
      paste(sprintf("\"%s\"", bad), collapse = ", ")))
  }
  class <- constraints[[class_column]]
  term <- as.character(constraints$term)
  k <- spec$n_classes
  varying <- colnames(spec$x)
  shared <- colnames(spec$z)
  if (anyNA(term) || !all(term %in% c(varying, shared))) {
    bad <- unique(term[is.na(term) | !term %in% c(varying, shared)])
    .latents_constraint_error(sprintf(paste(
      "`constraints$term` names %s, which %s not a term of the regression",
      "design; its terms are %s."), paste(sprintf("\"%s\"", bad), collapse = ", "),
      if (length(bad) == 1L) "is" else "are",
      paste(sprintf("\"%s\"", c(varying, shared)), collapse = ", ")))
  }
  common_row <- term %in% shared
  class_ok <- ifelse(common_row, is.na(class),
                     !is.na(class) & is.numeric(class) & class == floor(class) &
                       class >= 1 & class <= k)
  if (!is.numeric(class) && !all(is.na(class)) || !all(class_ok)) {
    .latents_constraint_error(sprintf(paste(
      "`constraints$%s` must hold a class number between 1 and %d for a",
      "class's own coefficient, and be `NA` for a term every class shares",
      "(`common`)."), class_column, k))
  }
  value <- if ("value" %in% columns) constraints$value else rep(NA_real_, length(term))
  equal <- if ("equal" %in% columns) as.character(constraints$equal) else
    rep(NA_character_, length(term))
  if (!is.numeric(value) && !all(is.na(value))) {
    .latents_constraint_error("`constraints$value` must be numeric, `NA` for an equality.")
  }
  value <- as.numeric(value)
  if (any(!is.na(value) & !is.na(equal)) || any(is.na(value) & is.na(equal))) {
    .latents_constraint_error(paste(
      "Each row of `constraints` either fixes a coefficient (`value`) or puts",
      "it in an equality set (`equal`), not both or neither."))
  }
  if (any(!is.finite(value[!is.na(value)]))) {
    .latents_constraint_error("A fixed coefficient must be a finite number.")
  }
  p <- length(varying)
  coordinate <- ifelse(common_row, p * k + match(term, shared),
                       (as.integer(class) - 1L) * p + match(term, varying))
  if (anyDuplicated(coordinate)) {
    at <- which(duplicated(coordinate))[[1L]]
    .latents_constraint_error(sprintf(paste(
      "`constraints` names the same coefficient more than once (%s, \"%s\");",
      "each coefficient is fixed or in one set."),
      if (common_row[[at]]) "shared" else sprintf("class %d", as.integer(class[[at]])),
      term[[at]]))
  }
  sizes <- table(equal[is.na(value)])
  if (any(sizes < 2L)) {
    .latents_constraint_error(sprintf(
      "An equality set needs at least two members; %s %s one.",
      paste(sprintf("\"%s\"", names(sizes)[sizes < 2L]), collapse = ", "),
      if (sum(sizes < 2L) == 1L) "has" else "have"))
  }
  n_regression <- p * k + length(shared)
  groups <- .latents_parameter_groups(coordinate, value, equal, n_regression,
                                      lower = -Inf, what = "coefficient")
  basis <- .mixture_constraint_basis(groups, n_regression)
  names_all <- c(paste0("class_", rep(seq_len(k), each = p), ".", rep(varying, k)),
                 if (length(shared)) paste0("common.", shared))
  table <- data.frame(class = ifelse(common_row, NA_integer_, as.integer(class)),
                      term = term, value = value, equal = equal,
                      stringsAsFactors = FALSE)
  list(table = table, basis = basis$N, offset = basis$offset, held = basis$held,
       free_names = names_all[basis$first], reduction = as.integer(n_regression - ncol(basis$N)),
       n_regression = as.integer(n_regression), n_classes = as.integer(k),
       varying = varying, shared = shared)
}

#' The affine chart of the constrained coefficients
#'
#' One free coordinate per unrestricted coefficient and per free equality
#' group, in the order of the group's first member; a fixed group has none.
#' @param groups From `.latents_parameter_groups()`.
#' @param n_regression Number of regression coordinates.
#' @return A list of `N` (coordinates by free coordinates, 0/1), `offset`
#'   (the fixed values), `held` (fixed coordinates) and `first` (the
#'   coordinate naming each free coordinate).
#' @noRd
.mixture_constraint_basis <- function(groups, n_regression) {
  group_of <- rep(NA_integer_, n_regression)
  group_of[groups$coordinate] <- groups$group
  fixed <- !is.na(group_of) & groups$groups$fixed[pmax(group_of, 1L)]
  offset <- numeric(n_regression)
  offset[fixed] <- groups$groups$value[group_of[fixed]]
  # A free coordinate is an unrestricted coefficient or a free group, keyed by
  # its first coordinate.
  key <- ifelse(is.na(group_of), paste0("c", seq_len(n_regression)),
                paste0("g", group_of))
  key[fixed] <- NA_character_
  first <- which(!is.na(key) & !duplicated(key))
  N <- matrix(0, n_regression, length(first))
  movable <- which(!is.na(key))
  N[cbind(movable, match(key[movable], key[first]))] <- 1
  list(N = N, offset = offset, held = fixed, first = first)
}

#' The packed regression coefficients of a parameter list
#' @param params A parameter list (`beta`, `common`).
#' @return `c(vec(beta), common)`.
#' @noRd
.mixture_regression_vector <- function(params) {
  c(as.vector(params$beta), unname(params$common))
}

#' Put a parameter list's coefficients on the constraints
#'
#' Fixed coefficients take their values and every equality set the average of
#' its members, so a start (or the zero start of the first M-step) begins on
#' the constrained set.
#' @param params A parameter list.
#' @param compiled From `.mixture_compile_constraints()`.
#' @return `params`, its coefficients on the constraints.
#' @noRd
.mixture_constrain_coefficients <- function(params, compiled) {
  theta <- .mixture_regression_vector(params)
  basis <- compiled$basis
  free <- if (ncol(basis) == 0L) numeric() else
    as.vector(crossprod(basis, theta)) / colSums(basis)
  .mixture_place_coefficients(params, compiled$offset + as.vector(basis %*% free))
}

#' Write packed regression coefficients into a parameter list
#' @param params A parameter list.
#' @param theta `c(vec(beta), common)`.
#' @return `params` with `beta` and `common` replaced.
#' @noRd
.mixture_place_coefficients <- function(params, theta) {
  n_beta <- length(params$beta)
  params$beta[] <- theta[seq_len(n_beta)]
  if (length(params$common) > 0L) params$common[] <- theta[n_beta + seq_along(params$common)]
  params
}

#' The basis of every packed parameter under coefficient constraints
#'
#' The regression block of `.mixture_pack()` maps through the constraints'
#' basis, every other coordinate through the identity.
#' @param spec The regression specification with `coefficient_constraints`.
#' @param theta The packed estimates.
#' @return A list of `M` (packed by free), `names` (of the free coordinates)
#'   and `held` (packed coordinates the constraints fix).
#' @noRd
.mixture_constraint_map <- function(spec, theta) {
  compiled <- spec$coefficient_constraints
  n_theta <- length(theta)
  n_regression <- compiled$n_regression
  rest <- n_theta - n_regression
  M <- matrix(0, n_theta, ncol(compiled$basis) + rest)
  M[seq_len(n_regression), seq_len(ncol(compiled$basis))] <- compiled$basis
  if (rest > 0L) {
    M[n_regression + seq_len(rest), ncol(compiled$basis) + seq_len(rest)] <- diag(rest)
  }
  free_names <- c(names(theta)[seq_len(n_regression)][
    .mixture_constraint_first(compiled$basis)],
    names(theta)[n_regression + seq_len(rest)])
  list(M = M, names = free_names,
       held = c(compiled$held, logical(rest)))
}

#' The coordinate naming each free column of a constraint basis
#' @param basis The 0/1 basis.
#' @return One coordinate per column.
#' @noRd
.mixture_constraint_first <- function(basis) {
  if (ncol(basis) == 0L) return(integer())
  apply(basis, 2L, function(column) which(column != 0)[[1L]])
}

#' Refuse coefficient constraints a regression fit does not meet
#'
#' @param family,random,known_class The fit's arguments.
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.mixture_check_constraint_options <- function(family, random, known_class) {
  given <- c(
    "`random` (a growth mixture)" = !is.null(random),
    "an ordinal or nominal outcome (their thresholds and category equations are not coefficients of one linear predictor)" =
      family %in% c("ordinal", "nominal"),
    "`known_class`" = !is.null(known_class))
  if (!any(given)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`constraints` fixes and equates the regression coefficients of a",
    "mixture regression or growth mixture; it is not combined with %s."),
    paste(names(given)[given], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' The coefficient constraints of a fit as a tidy table
#' @param x A `latents_mixture_regression` fit with constraints.
#' @return One row per constrained coefficient: `class` (`"class_k"`, or
#'   `"common"`), `term`, `constraint` (`"fixed"` or `"equal"`), `set`,
#'   `value` and `estimate`.
#' @noRd
.mixture_constraints_frame <- function(x) {
  compiled <- x$spec$coefficient_constraints
  table <- compiled$table
  params <- x$params
  estimate <- mapply(function(class, term) {
    if (is.na(class)) params$common[[match(term, compiled$shared)]] else
      params$beta[match(term, compiled$varying), class]
  }, table$class, table$term)
  data.frame(class = ifelse(is.na(table$class), "common", paste0("class_", table$class)),
             term = table$term,
             constraint = ifelse(is.na(table$value), "equal", "fixed"),
             set = table$equal, value = table$value, estimate = unname(estimate),
             stringsAsFactors = FALSE)
}

#' Does a relabelling of the classes leave the coefficient constraints as they are?
#' @param compiled A fit's coefficient constraints, or `NULL`.
#' @param order New class `j` is old class `order[j]`.
#' @return A single logical; `TRUE` without them.
#' @noRd
.mixture_constraints_preserved <- function(compiled, order) {
  if (is.null(compiled)) return(TRUE)
  table <- compiled$table
  key <- function(class) {
    sort(paste(class, table$term, table$value, table$equal, sep = "\r"))
  }
  identical(key(match(table$class, order)), key(table$class))
}

#' Print a regression fit's count of fixed and equal coefficients
#' @param x A `latents_mixture_regression` fit.
#' @return `x`, invisibly; prints one line when `x` has constraints.
#' @noRd
.mixture_print_constraints <- function(x) {
  compiled <- x$spec$coefficient_constraints
  if (is.null(compiled)) return(invisible(x))
  table <- compiled$table
  n_sets <- length(unique(stats::na.omit(table$equal)))
  cat(sprintf(paste("Constrained coefficients: %d fixed, %d held equal",
                    "in %d set%s; get_results(x, \"constraints\")\n"),
              sum(!is.na(table$value)), sum(!is.na(table$equal)), n_sets,
              if (n_sets == 1L) "" else "s"))
  invisible(x)
}
