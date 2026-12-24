# Shared by test-fmm-categorical-multifactor.R and the kit's compare.R
# (equivalence/fmm-categorical-multifactor/): the cases, their fits, and the
# reading of a fit against a reference's values. Definitions only.

#' The cases of the kit: data, indicators and fmm()'s arguments
#' @return A named list; each case has `data` (the kit's data set), `vars`,
#'   `n_factors`, `arguments`, `family` (per indicator, in `vars`' order),
#'   `n_cuts`, `ordinal_model`, `factors` (the reference's factor names) and
#'   `fixed_loadings` (indicators by factors: the fixed value, `NA` where a
#'   loading is estimated).
fmq_cases <- function() {
  u8 <- paste0("u", 1:8)
  u9 <- paste0("u", 1:9)
  two <- list(f1 = u8[1:4], f2 = u8[5:8])
  three <- list(f1 = u9[1:3], f2 = u9[4:6], f3 = u9[7:9])
  mixed <- c("o1", "o2", "b1", "c1", "o3", "b2", "b3", "c2")
  simple <- function(sets, vars, reference) {
    fixed <- vapply(sets, function(set) ifelse(vars %in% set, NA_real_, 0), numeric(length(vars)))
    if (reference) fixed[cbind(match(vapply(sets, `[[`, "", 1L), vars), seq_along(sets))] <- 1
    fixed
  }
  binary <- function(vars, data, n_factors, fixed, ...) {
    list(data = data, vars = vars, n_factors = n_factors,
         arguments = c(list(categorical = vars), list(...)),
         family = rep("binary", length(vars)), n_cuts = rep(1L, length(vars)),
         ordinal_model = "adjacent", factors = paste0("f", seq_len(ncol(fixed))),
         fixed_loadings = fixed)
  }
  reference_first <- c("u1", "u5", "u2", "u3", "u4", "u6", "u7", "u8")
  list(
    cfa2_equal = binary(u8, "cfa2", two, simple(two, u8, FALSE)),
    cfa2_varying = binary(u8, "cfa2", two, simple(two, u8, TRUE), loadings = "varying",
                          factor_variances = "varying"),
    efa2 = binary(u8, "cfa2", 2, cbind(rep(NA_real_, 8), c(0, rep(NA_real_, 7)))),
    efa2_reference = binary(reference_first, "cfa2", 2,
                            cbind(c(1, 0, rep(NA_real_, 6)), c(0, 1, rep(NA_real_, 6))),
                            factor_variances = "varying"),
    rasch2 = binary(u8, "cfa2", two, is.na(simple(two, u8, FALSE)) * 1, loadings = "rasch",
                    factor_variances = "varying"),
    cfa3_equal = binary(u9, "cfa3", three, simple(three, u9, FALSE)),
    mixed2_means = list(
      data = "mixed2", vars = mixed,
      n_factors = list(f1 = mixed[1:4], f2 = mixed[5:8]),
      arguments = list(categorical = c("b1", "b2", "b3"), ordinal = c("o1", "o2", "o3"),
                       count = c("c1", "c2"), ordinal_model = "cumulative",
                       intercepts = "equal", factor_variances = "varying"),
      family = c("ordinal", "ordinal", "binary", "count", "ordinal", "binary", "binary", "count"),
      n_cuts = c(3L, 3L, 1L, 1L, 3L, 1L, 1L, 1L), ordinal_model = "cumulative",
      factors = c("f1", "f2"),
      fixed_loadings = simple(list(f1 = mixed[1:4], f2 = mixed[5:8]), mixed, TRUE)))
}

#' Fit one case
#' @param case An element of `fmq_cases()`.
#' @param data The case's data frame.
#' @param search `n_starts`, `n_screen` and `seed`.
#' @return The fit, its expected warnings muffled.
fmq_fit <- function(case, data, search = list(n_starts = 3, n_screen = 10, seed = 1)) {
  quietly(do.call(fmm, c(list(data = data, vars = case$vars, n_profiles = 2,
                              n_factors = case$n_factors), case$arguments, search)))
}

#' A reference's values under the names of a fit's coefficients
#'
#' The reference names every parameter by its class (`profile_1`, ...) and
#' its own factor names; a parameter the fit shares between the profiles is
#' the reference's value in the first, and the fit's factor names are
#' replaced by the reference's (`factor_1` by `f1`).
#' @param fit The fit.
#' @param values A named list or vector of the reference's values.
#' @return A vector named as `coef(fit)`.
fmq_reference_vector <- function(fit, values) {
  values <- unlist(values)
  wanted <- sub("\\.shared\\.", ".profile_1.", names(coef(fit)))
  wanted <- gsub("factor_([0-9]+)", "f\\1", wanted)
  stopifnot("the reference names every coefficient of the fit" = all(wanted %in% names(values)))
  stats::setNames(values[wanted], names(coef(fit)))
}

#' The fit's values with its two profiles exchanged
#'
#' The profiles change places; with shared thresholds the second profile's
#' factors become the reference, `f' = f - alpha_2`, so every threshold moves
#' by `lambda' alpha_2`, a count's intercept the other way, and the free
#' factor means become `-alpha_2`.
#' @param point A coefficient vector of the fit.
#' @param spec The fit's specification.
#' @return The vector of the other labelling.
fmq_swap <- function(point, spec) {
  parameters <- latents:::.fmq_unpack(point, spec)
  shift <- parameters$means[2L, ]
  latents:::.fmq_pack(spec, list(
    pi = rev(exp(parameters$log_pi)),
    thresholds = lapply(seq_along(parameters$thresholds), function(item) {
      block <- parameters$thresholds[[item]]
      if (identical(spec$intercepts, "equal")) {
        sign <- if (identical(spec$family[item], "count")) 1 else -1
        return(block + sign * sum(parameters$loadings[1L, item, ] * shift))
      }
      block[2:1, , drop = FALSE]
    }),
    loadings = parameters$loadings[2:1, , , drop = FALSE],
    means = sweep(parameters$means[2:1, , drop = FALSE], 2L, shift),
    covariances = parameters$covariances[2:1]))
}

#' A reference's values with each free factor sign turned to the fit's
#'
#' Where no loading is fixed at one, a factor and its loadings can change
#' sign together (and the factor's covariances with the others): the
#' reference's sign is turned where its loadings on a factor point against
#' the fit's.
#' @param reference A vector named as `coef(fit)`.
#' @param estimate The fit's coefficients, in the same labelling.
#' @param spec The fit's specification.
#' @return `reference`, with the signs of the fit.
fmq_orient <- function(reference, estimate, spec) {
  Reduce(function(current, factor) {
    loadings <- grep(sprintf("^loading\\..*\\.%s$", factor), names(current))
    if (!length(loadings) || sum(current[loadings] * estimate[loadings]) >= 0) return(current)
    covariances <- grep(sprintf("^factor_covariance\\..*\\.%s(\\.|$)", factor), names(current))
    means <- grep(sprintf("^factor_mean\\..*\\.%s$", factor), names(current))
    turned <- c(loadings, covariances, means)
    current[turned] <- -current[turned]
    current
  }, if (isTRUE(spec$reference) || isTRUE(spec$rasch)) character() else spec$factor_names,
  reference)
}

#' The fit's estimates and standard errors in a reference's labelling
#' @param fit The fit.
#' @param values The reference's values (`fmq_reference_vector()` reads them).
#' @param vcov_type `"observed"` or `"robust"`.
#' @return A list: `table` (parameter, estimate, standard_error), `reference`
#'   (the reference's values, signs turned to the fit's) and `order` (the
#'   fit's profile that is the reference's first, second).
fmq_aligned <- function(fit, values, vcov_type = "observed") {
  spec <- fit$spec
  theta <- coef(fit)
  reference <- fmq_reference_vector(fit, values)
  covariance <- vcov(fit, type = vcov_type)
  swapped <- fmq_swap(theta, spec)
  distance <- function(point) sum((point - fmq_orient(reference, point, spec))^2)
  order <- 1:2
  if (distance(swapped) < distance(theta)) {
    jacobian <- latents:::.inference_numeric_jacobian(function(point) fmq_swap(point, spec), theta,
                                                      scale = sqrt(diag(covariance)))
    covariance <- jacobian %*% covariance %*% t(jacobian)
    theta <- swapped
    order <- 2:1
  }
  list(table = data.frame(parameter = names(theta), estimate = unname(theta),
                          standard_error = sqrt(diag(covariance)), row.names = NULL),
       reference = fmq_orient(reference, theta, spec), order = order)
}

#' A fit's class probabilities and factor scores, one row per response pattern
#' @param fit The fit.
#' @param data The data it was fitted to.
#' @param items The indicators in the reference's order (its pattern key).
#' @param order The fit's profile that is the reference's first, second.
#' @return A data frame: `pattern`, `profile_1`, `profile_2` and one column
#'   per factor (named `f1`, ...), sorted by pattern.
fmq_by_pattern <- function(fit, data, items, order = 1:2) {
  pattern <- do.call(paste, c(lapply(data[items], as.character), sep = " "))
  first <- !duplicated(pattern)
  scores <- fit$factor_scores
  wide <- vapply(fit$factor_names, function(name) {
    scores$estimate[scores$factor == name][order(scores$row[scores$factor == name])]
  }, numeric(nrow(data)))
  table <- data.frame(pattern = pattern[first],
                      profile_1 = fit$posteriors[first, order[1L]],
                      profile_2 = fit$posteriors[first, order[2L]],
                      stats::setNames(as.data.frame(wide[first, , drop = FALSE]),
                                      paste0("f", seq_len(ncol(wide)))),
                      row.names = NULL)
  table[order(table$pattern), ]
}

#' The likelihood of a fit's estimates from the model's definition
#' @param fit The fit.
#' @param case The case (`fmq_cases()`).
#' @param data The data.
#' @param n_nodes Nodes per factor of the fixed rule.
#' @return The result of `fmr_multifactor_likelihood()`.
fmq_independent <- function(fit, case, data, n_nodes) {
  estimate <- coef(fit)
  names(estimate) <- gsub("factor_([0-9]+)", "f\\1", names(estimate))
  parameters <- fmr_multifactor_parameters(estimate, case$vars, case$family, case$n_cuts, 2L,
                                           case$factors, case$fixed_loadings)
  codes <- vapply(seq_along(case$vars), function(item) {
    column <- data[[case$vars[item]]]
    if (identical(case$family[item], "count")) as.numeric(column) else as.numeric(column) + 1
  }, numeric(nrow(data)))
  fmr_multifactor_likelihood(codes, parameters, case$family, case$ordinal_model, n_nodes)
}
