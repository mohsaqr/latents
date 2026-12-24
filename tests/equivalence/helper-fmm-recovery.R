# Monte Carlo recovery of factor mixture models, fmm(): the designs, one
# replicate, and the summary. Used by test-fmm-recovery.R (a small pinned
# subset) and by the studies of equivalence/fmm-recovery/ (200 replicates,
# two sample sizes per design).
#
# Every dataset is drawn in base R from the model's definition by the
# generators of helper-factor-mixture-reference.R, which call nothing of
# latents; the truth is the generating parameters, restated in the
# parameterisation the fit reports (reference loading, reference profile).
# The fitted profiles are matched to the generating ones by the labelling
# whose truth is nearest the estimates in standard errors, and a parameter of
# one profile is then named by its generating profile (g1, g2), so that the
# replicates of one parameter are summarised together whatever number the fit
# gave the profile. Where the model has a reference profile (equal
# intercepts: the first fitted profile's factor mean is zero; a class logit
# against another profile), the parameters stated relative to it differ with
# the labelling. One that only changes sign (a logit of two profiles, a
# factor mean against the reference's) is stated for one labelling
# (fmv_orient()); the others (the shared intercepts, which are the reference
# profile's means) are summarised apart, one row per generating value,
# with about half of the replicates each. Whether a standard error is the
# spread of its estimate does not depend on the labelling, so the SE ratio
# and the coverage are also given pooled over a parameter's generating
# values (the estimates centred at their own mean within each).
#
# For every parameter and each covariance of the estimates ("observed", the
# default, and "robust", the sandwich):
#   bias       mean of the estimates minus the truth,
#   rmse       root mean squared error,
#   se_ratio   mean standard error / standard deviation of the estimates,
#   coverage   share of the intervals estimate +- qnorm(.975) SE that hold
#              the truth,
# on the scale the fit reports the parameter and its standard error on.

#' Adjusted Rand index of two partitions (Hubert & Arabie, 1985)
#' @param first,second Two labellings of the same rows.
#' @return One number: 1 for the same partition, about 0 for independent ones.
fmv_adjusted_rand <- function(first, second) {
  stopifnot("the labellings must have one value per row" = length(first) == length(second))
  pairs <- function(count) sum(count * (count - 1) / 2)
  cells <- table(first, second)
  both <- pairs(cells)
  rows <- pairs(rowSums(cells))
  columns <- pairs(colSums(cells))
  expected <- rows * columns / pairs(length(first))
  if (isTRUE(all.equal((rows + columns) / 2, expected))) return(1)
  (both - expected) / ((rows + columns) / 2 - expected)
}

#' Share of rows put in their generating class, under the best labelling
#' @param truth,assigned The generating and the assigned classes.
#' @return One number.
fmv_agreement <- function(truth, assigned) {
  cells <- table(truth, assigned)
  k <- max(dim(cells))
  square <- matrix(0, k, k)
  square[seq_len(nrow(cells)), seq_len(ncol(cells))] <- cells
  max(vapply(fmr_orders(k), function(order) sum(square[cbind(seq_len(k), order)]),
             numeric(1))) / length(truth)
}

#' The generating parameters under the labelling nearest the estimates
#'
#' As `fmr_best_truth()`, for estimates of which some have no standard error
#' (a variance on its bound): those count on the scale of the median error.
#' @param estimates,errors Named estimates and standard errors.
#' @param truth_for A function of one labelling that returns the truth, named
#'   as the estimates are.
#' @param orders The candidate labellings.
#' @return A list: `truth`, the truth of the nearest labelling, and `order`,
#'   that labelling.
fmv_best_truth <- function(estimates, errors, truth_for, orders) {
  usable <- is.finite(errors) & errors > 0
  scale <- ifelse(usable, errors, if (any(usable)) stats::median(errors[usable]) else 1)
  names(scale) <- names(estimates)
  candidates <- lapply(orders, truth_for)
  distance <- vapply(candidates, function(truth) {
    sum(((estimates[names(truth)] - truth) / scale[names(truth)])^2)
  }, numeric(1))
  list(truth = candidates[[which.min(distance)]], order = orders[[which.min(distance)]])
}

#' Name the profiles in parameter names by their generating profiles
#' @param keys Parameter names that hold `<prefix><number>`.
#' @param order Fitted profile i is generating profile `order[i]`.
#' @param prefix What precedes a profile's number in the names.
#' @param generating What precedes the generating profile's number.
#' @return The names, `profile_1` now `g<order[1]>` and so on.
fmv_generating_names <- function(keys, order, prefix = "profile_", generating = "g") {
  marked <- Reduce(function(names, fitted) {
    gsub(sprintf("%s%d(?![0-9])", prefix, fitted), sprintf("\001%d", order[[fitted]]), names,
         perl = TRUE)
  }, seq_along(order), keys)
  gsub("\001", generating, marked, fixed = TRUE)
}

# ---- what a fit reports: one row per free parameter ------------------------

#' Rows of a fit of continuous indicators without a structural part
#'
#' The factor tables of `get_results()` and the profile proportions of
#' `parameter_inference()`. The sign of a factor of a mixture of factor
#' analysers is free: each profile's column of loadings is given the sign
#' that makes its sum positive.
#' @param fit An `fmm()` fit of class `multilpa`.
#' @param type `"observed"` or `"robust"`.
#' @param clark Whether the model is one of Clark et al.'s (factor means and
#'   covariances reported) or a mixture of factor analysers.
#' @return A data frame: `key`, `table`, `profile`, `cell`, `estimate`, `se`
#'   and `shared`, whether the profiles share the parameter.
fmv_rows_profile <- function(fit, type, clark) {
  table <- function(what) as.data.frame(get_results(fit, what, vcov_type = type))
  long <- function(name, frame, value, cell, error = "standard_error") {
    estimate <- frame[[value]]
    if (identical(name, "loadings") && !clark) {
      estimate <- estimate * stats::ave(estimate, frame$profile, frame$factor,
                                        FUN = function(column) sign(sum(column)))
    }
    data.frame(table = name, profile = frame$profile, cell = cell, estimate = estimate,
               se = frame[[error]])
  }
  loadings <- table("loadings")
  unique <- table("unique_variances")
  inference <- as.data.frame(parameter_inference(fit, vcov_type = type))
  means <- inference[inference$parameter == "mean", ]
  shares <- inference[inference$parameter == "probability" & inference$level == "profile", ]
  shares <- shares[-nrow(shares), ]
  number <- function(label) as.integer(sub("^profile_([0-9]+).*$", "\\1", label))
  rows <- rbind(
    long("loadings", loadings, "loading", paste(loadings$indicator, loadings$factor)),
    long("unique_variances", unique, "unique_variance", unique$indicator),
    if (clark) {
      intercepts <- table("intercepts")
      factor_means <- table("factor_means")
      covariances <- table("factor_covariances")
      rbind(long("intercepts", intercepts, "intercept", intercepts$indicator),
            long("factor_means", factor_means, "mean", factor_means$factor),
            long("factor_covariances", covariances, "covariance",
                 paste(covariances$factor, covariances$with)))
    } else {
      data.frame(table = "intercepts", profile = number(means$outcome), cell = means$term,
                 estimate = means$estimate, se = means$standard_error)
    },
    data.frame(table = "proportion", profile = number(shares$outcome), cell = "share",
               estimate = shares$estimate, se = shares$standard_error))
  rows <- rows[!is.na(rows$se) | rows$table == "proportion", ]
  # A parameter shared by profiles or indicators is one row (equal to ten digits).
  value <- paste(rows$table, signif(rows$estimate, 10))
  rows$shared <- as.vector(tapply(rows$profile, value, function(own) length(unique(own)) > 1L)[value])
  rows <- rows[!duplicated(value), ]
  rows$key <- paste(rows$table, rows$profile, rows$cell)
  rows
}

#' Truth of the rows of `fmv_rows_profile()` under one labelling
#' @param rows The rows.
#' @param parts One generating part per fitted profile (`fmr_relabel_parts()`).
#' @param shares The generating proportions of the fitted profiles.
#' @param clark As in `fmv_rows_profile()`.
#' @return A named vector.
fmv_truth_profile <- function(rows, parts, shares, clark) {
  values <- vapply(seq_len(nrow(rows)), function(row) {
    part <- parts[[rows$profile[[row]]]]
    cell <- strsplit(rows$cell[[row]], " ", fixed = TRUE)[[1L]]
    switch(rows$table[[row]],
           loadings = part$lambda[cell[[1L]], cell[[2L]]],
           unique_variances = part$theta[[cell]],
           intercepts = if (clark) part$nu[[cell]] else fmr_factor_moments(part)$mean[[cell]],
           factor_means = part$alpha[[cell]],
           factor_covariances = part$psi[cell[[1L]], cell[[2L]]],
           proportion = shares[[rows$profile[[row]]]])
  }, numeric(1))
  stats::setNames(values, rows$key)
}

#' Rows of a structural fit: its coefficients table
#' @param fit A `latents_fmm_structural` fit.
#' @param type `"observed"` or `"robust"`.
#' @return A data frame: `key`, `parameter`, `outcome`, `term`, `estimate`, `se`.
fmv_rows_structural <- function(fit, type) {
  table <- as.data.frame(fit, vcov_type = type)
  data.frame(key = paste(table$parameter, table$outcome, table$term),
             parameter = table$parameter, outcome = table$outcome, term = table$term,
             estimate = table$estimate, se = table$standard_error)
}

#' Rows of a fit whose parameters are `coef()` and `vcov()`
#' @param fit A categorical or a two-level fit.
#' @param type `"observed"` or `"robust"`.
#' @return A data frame: `key`, `estimate`, `se`.
fmv_rows_coef <- function(fit, type) {
  estimates <- coef(fit)
  variance <- diag(vcov(fit, type = type))
  data.frame(key = names(estimates), estimate = unname(estimates),
             se = sqrt(ifelse(variance >= 0, variance, NA_real_)))
}

# ---- one replicate ----------------------------------------------------------

#' Draw one dataset of a design, fit it and line the estimates up with the truth
#'
#' A fit that raises an error is a replicate with no rows and the error's
#' message; warnings are counted by class and do not stop the replicate.
#' @param design One element of `fmv_designs()`.
#' @param n The sample size (clusters, for a two-level design).
#' @param seed The seed of the draw.
#' @return A list: `meta` (one row: `seed`, `n`, `fitted`, `converged`,
#'   `log_likelihood`, `adjusted_rand`, `agreement`, `smallest_share`,
#'   `seconds`, `warnings`, `error`) and `rows` (`key`, the parameter named by
#'   generating profiles; `fitted_key`; `truth`, `estimate`, `se_observed`,
#'   `se_robust`), `NULL` when the fit failed.
fmv_replicate <- function(design, n, seed) {
  data <- design$draw(n, seed)
  drawn <- attr(data, "profile")
  warned <- character()
  started <- proc.time()[["elapsed"]]
  result <- tryCatch(withCallingHandlers({
    fit <- design$fit(data)
    observed <- design$rows(fit, "observed")
    robust <- design$rows(fit, "robust")
    stopifnot("both covariances report the same parameters" =
                identical(observed$key, robust$key))
    best <- fmv_best_truth(stats::setNames(observed$estimate, observed$key),
                           stats::setNames(observed$se, observed$key),
                           function(order) design$truth(observed, order), design$orders)
    truth <- best$truth
    named <- design$canonical(observed, best$order)
    stopifnot("every reported parameter has a generating value" =
                setequal(names(truth), observed$key),
              "the parameters keep distinct names under the generating labels" =
                !anyDuplicated(named))
    assigned <- design$assigned(fit)
    list(rows = data.frame(key = named, fitted_key = observed$key,
                           truth = unname(truth[observed$key]),
                           estimate = observed$estimate, se_observed = observed$se,
                           se_robust = robust$se),
         converged = isTRUE(design$converged(fit)), log_likelihood = as.numeric(logLik(fit)),
         adjusted_rand = fmv_adjusted_rand(drawn, assigned),
         agreement = fmv_agreement(drawn, assigned),
         smallest_share = min(tabulate(assigned)) / length(assigned))
  }, warning = function(condition) {
    warned <<- c(warned, class(condition)[[1L]])
    invokeRestart("muffleWarning")
  }), error = function(condition) conditionMessage(condition))
  failed <- is.character(result)
  pick <- function(name) if (failed) NA_real_ else result[[name]]
  list(meta = data.frame(
    seed = seed, n = n, fitted = !failed, converged = !failed && result$converged,
    log_likelihood = pick("log_likelihood"), adjusted_rand = pick("adjusted_rand"),
    agreement = pick("agreement"), smallest_share = pick("smallest_share"),
    seconds = proc.time()[["elapsed"]] - started,
    warnings = paste(sort(unique(warned)), collapse = " "),
    error = if (failed) result else ""),
    rows = if (failed) NULL else result$rows)
}

#' State the parameters that only change sign with the labelling for one labelling
#'
#' With two profiles, a class logit against the other profile, and a factor
#' mean against the reference profile's, are the same parameter with the
#' other sign under the other labelling: the row named for `g1` becomes the
#' row for `g2`, estimate and truth negated. A parameter whose sign the fit
#' fixes (the effect of a cluster on the class logit) is only renamed, and a
#' share tabled for one fitted profile is the other profile's taken from 1.
#' @param rows Rows of `fmv_replicate()`.
#' @param flip,rename,complement Regular expressions of the keys to negate
#'   and rename, of those to rename, and of those to take from 1 and rename.
#' @return The rows.
fmv_orient <- function(rows, flip = character(), rename = character(), complement = character()) {
  matched <- function(patterns) {
    grepl("g1", rows$key, fixed = TRUE) &
      Reduce(`|`, lapply(patterns, grepl, x = rows$key), logical(nrow(rows)))
  }
  negated <- matched(flip)
  taken <- matched(complement)
  moved <- negated | taken | matched(rename)
  rows$estimate[negated] <- -rows$estimate[negated]
  rows$truth[negated] <- -rows$truth[negated]
  rows$estimate[taken] <- 1 - rows$estimate[taken]
  rows$truth[taken] <- 1 - rows$truth[taken]
  rows$key[moved] <- sub("g1", "g2", rows$key[moved], fixed = TRUE)
  rows
}

#' Summarise the replicates of one design and sample size
#' @param replicates A list of `fmv_replicate()` results.
#' @param design The design, for its `flip`, `rename` and `complement` (`fmv_orient()`), or
#'   `NULL` to summarise the rows as they are.
#' @param level The confidence level of the intervals.
#' @return A list: `parameters` (one row per parameter and generating value:
#'   a parameter stated relative to a reference profile has one row per
#'   labelling; `key`, `truth`,
#'   `replicates`, `mean`, `bias`, `bias_mcse`, `sd`, `rmse`, and for each
#'   covariance `mean_se_*`, `se_ratio_*`, `coverage_*`, `intervals_*`, the
#'   number of replicates with a standard error, and `se_ratio_pooled_*`,
#'   `coverage_pooled_*`, `intervals_pooled_*`, the same over every
#'   generating value of the parameter, and `median_se_over_mad_*`, the median
#'   standard error over the scaled median absolute deviation of the
#'   estimates, which a few replicates at another solution do not move) and `design` (one row:
#'   replicates drawn, fitted, converged, kept, mean adjusted Rand index and
#'   agreement, mean seconds).
fmv_summarise <- function(replicates, design = NULL, level = 0.95) {
  meta <- do.call(rbind, lapply(replicates, `[[`, "meta"))
  kept <- meta$fitted & meta$converged
  rows <- do.call(rbind, lapply(replicates[kept], `[[`, "rows"))
  if (!is.null(design)) {
    # A design without such parameters has no `flip` or `rename`.
    rows <- fmv_orient(rows, as.character(design$flip), as.character(design$rename),
                       as.character(design$complement))
  }
  critical <- stats::qnorm(1 - (1 - level) / 2)
  group <- paste(rows$key, signif(rows$truth, 8))
  parameters <- do.call(rbind, lapply(split(rows, factor(group, unique(group))),
                                      function(own) {
    error <- own$estimate - own$truth
    of <- function(se) {
      has <- is.finite(se)
      if (sum(has) < 2L) return(c(NA_real_, NA_real_, NA_real_, sum(has)))
      c(mean(se[has]), mean(se[has]) / stats::sd(own$estimate[has]),
        mean(abs(error[has]) <= critical * se[has]), sum(has))
    }
    observed <- of(own$se_observed)
    robust <- of(own$se_robust)
    data.frame(key = own$key[[1L]], truth = mean(own$truth), replicates = nrow(own),
               mean = mean(own$estimate), bias = mean(error),
               bias_mcse = stats::sd(error) / sqrt(nrow(own)), sd = stats::sd(own$estimate),
               rmse = sqrt(mean(error^2)),
               mean_se_observed = observed[[1L]], se_ratio_observed = observed[[2L]],
               coverage_observed = observed[[3L]], intervals_observed = observed[[4L]],
               mean_se_robust = robust[[1L]], se_ratio_robust = robust[[2L]],
               coverage_robust = robust[[3L]], intervals_robust = robust[[4L]])
  }))
  # Over every generating value of a parameter: the mean standard error
  # against the spread of the estimates about their own mean within each.
  centred <- rows$estimate - stats::ave(rows$estimate, group)
  pooled <- do.call(rbind, lapply(split(seq_len(nrow(rows)), factor(rows$key, unique(rows$key))),
                                  function(own) {
    of <- function(se) {
      has <- is.finite(se)
      free <- sum(has) - length(unique(group[own][has]))
      if (free < 1L) return(c(NA_real_, NA_real_, sum(has), NA_real_))
      c(mean(se[has]) / sqrt(sum(centred[own][has]^2) / free),
        mean(abs(rows$estimate[own][has] - rows$truth[own][has]) <= critical * se[has]),
        sum(has),
        # The same ratio by statistics a few replicates cannot carry: the
        # median standard error over the scaled median absolute deviation.
        stats::median(se[has]) / stats::mad(centred[own][has]))
    }
    observed <- of(rows$se_observed[own])
    robust <- of(rows$se_robust[own])
    data.frame(key = rows$key[[own[[1L]]]],
               se_ratio_pooled_observed = observed[[1L]], coverage_pooled_observed = observed[[2L]],
               intervals_pooled_observed = observed[[3L]],
               se_ratio_pooled_robust = robust[[1L]], coverage_pooled_robust = robust[[2L]],
               intervals_pooled_robust = robust[[3L]],
               median_se_over_mad_observed = observed[[4L]], median_se_over_mad_robust = robust[[4L]])
  }))
  parameters <- cbind(parameters, pooled[match(parameters$key, pooled$key), -1L])
  parameters <- parameters[order(parameters$key, parameters$truth), ]
  parameters <- parameters[order(match(parameters$key, unique(rows$key))), ]
  rownames(parameters) <- NULL
  list(parameters = parameters,
       design = data.frame(
         n = meta$n[[1L]], replicates = nrow(meta), fitted = sum(meta$fitted),
         converged = sum(meta$converged), kept = sum(kept),
         adjusted_rand = mean(meta$adjusted_rand[kept]), agreement = mean(meta$agreement[kept]),
         smallest_share = mean(meta$smallest_share[kept]), seconds = mean(meta$seconds),
         warned = sum(nzchar(meta$warnings))))
}

# ---- the designs --------------------------------------------------------------

#' The recovery designs of fmm()
#'
#' Two profiles throughout. Continuous designs have six indicators and
#' profile shares 0.6 and 0.4.
#' The fits take few starts (four; two of eight screened for categorical
#' indicators): the model fitted is the generating one, and more starts ended
#' at the same maximum where tried (equivalence/fmm-recovery/README.md).
#' @return A named list of designs: `label`, `family` (the group of the
#'   study), `sizes` (the two sample sizes: rows, or clusters for a two-level
#'   design), `replicates` (datasets of each size in the study), `draw(n, seed)`, `fit(data)`, `rows(fit, type)`,
#'   `truth(rows, order)`, `canonical(rows, order)` (the parameters' names
#'   under the generating labels), `flip`, `rename` and `complement` (`fmv_orient()`), `orders`,
#'   `assigned(fit)`, `converged(fit)` and
#'   `covers` (the functions the design is evidence for).
fmv_designs <- function() {
  vars <- paste0("y", 1:6)
  nu <- c(0, 0.5, -0.3, 0.2, 1, -0.5)
  # The second profile's means: a shift across the loadings' direction, a
  # Mahalanobis distance of about 3 between the profiles.
  shifted <- nu + c(1, -0.8, 0.9, -1, 0.8, -0.9)
  lambda <- c(1, 0.8, 0.7, 0.9, 0.6, 0.75)
  theta <- c(0.5, 0.4, 0.6, 0.5, 0.7, 0.4)
  logit <- 0.4
  shares <- stats::plogis(c(logit, -logit))
  assigned <- function(fit) {
    table <- as.data.frame(get_results(fit, "assignments"))
    if (is.null(table$row)) table$profile else table$profile[order(table$row)]
  }
  converged <- function(fit) fit$converged
  part <- function(nu, lambda, theta, alpha = 0, psi = 1, factors = "factor_1") {
    fmr_named_part(vars, factors, nu = nu, lambda = lambda, theta = theta, alpha = alpha,
                   psi = psi)
  }
  # A factor mixture of continuous indicators without a structural part.
  # `drawn`: the parts the data are drawn from, when they are not `parts`
  # (a zero factor variance has no Cholesky factor).
  continuous <- function(label, parts, arguments, clark, equal_intercepts = FALSE,
                         drawn = parts) {
    list(label = label, family = if (clark) "clark" else "mfa", sizes = c(300L, 1000L),
         replicates = c(200L, 200L),
         draw = function(n, seed) {
           fmr_simulate_factor_mixture(n, drawn, rbind(logit, 0), seed = seed)
         },
         fit = function(data) {
           do.call(fmm, c(list(data, vars, n_profiles = 2, n_starts = 4, seed = 1), arguments))
         },
         rows = function(fit, type) fmv_rows_profile(fit, type, clark),
         truth = function(rows, order) {
           fmv_truth_profile(rows, fmr_relabel_parts(parts, order, equal_intercepts),
                             shares[order], clark)
         },
         canonical = function(rows, order) {
           paste(rows$table, ifelse(rows$shared, "shared", paste0("g", order[rows$profile])),
                 rows$cell)
         },
         flip = if (equal_intercepts) "^factor_means g1 ",
         # The share is tabled for the first fitted profile alone.
         complement = "^proportion g1 share$",
         orders = fmr_orders(2L), assigned = assigned, converged = converged,
         covers = c("fmm()", "get_results.multilpa()", "parameter_inference()"))
  }
  two <- c("f1", "f2")
  simple <- cbind(c(1, 0.8, 0.7, 0, 0, 0), c(0, 0, 0, 1, 0.9, 0.75))
  profile_designs <- list(
    mfa_ccu = continuous(
      "mixture of factor analysers CCU, one factor",
      list(part(nu, lambda, theta), part(shifted, lambda, theta)),
      list(loadings = "equal", variance_model = "equal"), clark = FALSE),
    mfa_uuu = continuous(
      "mixture of factor analysers UUU, one factor",
      list(part(nu, lambda, theta),
           part(shifted, c(0.5, 0.9, 1.1, 0.6, 0.8, 1), c(0.3, 0.6, 0.4, 0.7, 0.5, 0.6))),
      list(loadings = "varying", variance_model = "varying"), clark = FALSE),
    mfa_ccc = continuous(
      "mixture of factor analysers CCC (one unique variance), one factor",
      list(part(nu, lambda, rep(0.5, 6L)), part(shifted, lambda, rep(0.5, 6L))),
      list(loadings = "equal", variance_model = "isotropic"), clark = FALSE),
    mfa_ccu2 = continuous(
      "mixture of factor analysers CCU, two exploratory factors",
      lapply(list(nu, shifted), function(centre) {
        part(centre, cbind(c(1, 0.8, 0.7, 0.3, 0.2, 0.1), c(0, 0.2, 0.3, 0.8, 0.9, 0.7)),
             theta, alpha = c(0, 0), psi = diag(2L), factors = c("factor_1", "factor_2"))
      }),
      list(n_factors = 2, loadings = "equal", variance_model = "equal"), clark = FALSE),
    fmm1 = continuous(
      "FMM-1, latent class factor analysis",
      list(part(nu, lambda, theta, psi = 0), part(nu, lambda, theta, alpha = 1.3, psi = 0)),
      list(intercepts = "equal", factor_variances = "zero"), clark = TRUE,
      equal_intercepts = TRUE,
      drawn = list(part(nu, 0, theta), part(nu + 1.3 * lambda, 0, theta))),
    fmm2e = continuous(
      "FMM-2E, equal intercepts, factor mean by profile, factor variance equal",
      list(part(nu, lambda, theta), part(nu, lambda, theta, alpha = 3)),
      list(intercepts = "equal", factor_variances = "equal"), clark = TRUE,
      equal_intercepts = TRUE),
    fmm2 = continuous(
      "FMM-2, equal intercepts, factor mean and variance by profile",
      list(part(nu, lambda, theta), part(nu, lambda, theta, alpha = 3, psi = 0.5)),
      list(intercepts = "equal", factor_variances = "varying"), clark = TRUE,
      equal_intercepts = TRUE),
    fmm3 = continuous(
      "FMM-3, intercepts and factor variance by profile",
      list(part(nu, lambda, theta), part(shifted, lambda, theta, psi = 2)),
      list(factor_variances = "varying"), clark = TRUE),
    fmm4 = continuous(
      "FMM-4, intercepts, loadings and factor variance by profile",
      list(part(nu, lambda, theta),
           part(shifted, c(1, 1.2, 0.5, 0.6, 1.1, 0.9), theta, psi = 1.5)),
      list(loadings = "varying", factor_variances = "varying"), clark = TRUE),
    fmm2_two = continuous(
      "FMM-2, two confirmatory factors",
      list(part(nu, simple, theta, alpha = c(0, 0), psi = rbind(c(1, 0.3), c(0.3, 0.8)),
                factors = two),
           part(nu, simple, theta, alpha = c(2.5, -2), psi = rbind(c(0.6, -0.1), c(-0.1, 1.2)),
                factors = two)),
      list(n_factors = list(f1 = vars[1:3], f2 = vars[4:6]), intercepts = "equal",
           factor_variances = "varying"), clark = TRUE, equal_intercepts = TRUE))

  # Structural factor mixtures: the coefficients table.
  structural <- function(label, parts, logit, covariates, membership, arguments, n_starts = 4) {
    list(label = label, family = "structural", sizes = c(500L, 1000L),
         replicates = c(200L, 200L),
         draw = function(n, seed) {
           fmr_simulate_factor_mixture(n, parts, logit, covariates, membership, seed = seed)
         },
         fit = function(data) {
           do.call(fmm, c(list(data, vars, n_profiles = 2, n_starts = n_starts, seed = 1), arguments))
         },
         rows = fmv_rows_structural,
         truth = function(rows, order) {
           moved <- logit[order, , drop = FALSE]
           moved <- sweep(moved, 2L, moved[length(order), ])
           stats::setNames(fmr_structural_truth(rows, fmr_relabel_parts(parts, order, TRUE),
                                                moved), rows$key)
         },
         canonical = function(rows, order) fmv_generating_names(rows$key, order),
         # A factor mean is against the reference profile's only where no
         # regression among the factors differs by profile.
         flip = c("^logit g1 ", if (is.null(arguments$n_factors)) "^factor_mean g1 "),
         # Otherwise it is the non-reference profile's mean under either
         # labelling: one key, a row for each generating value.
         rename = if (!is.null(arguments$n_factors)) "^factor_mean g1 ",
         orders = fmr_orders(2L), assigned = assigned, converged = converged,
         covers = c("fmm()", "as.data.frame.latents_fmm_structural()",
                    "vcov.latents_fmm_structural()"))
  }
  membership <- function(intercept, slope = NULL) {
    terms <- c("(Intercept)", if (!is.null(slope)) "x1")
    matrix(c(intercept, 0, slope, if (!is.null(slope)) 0), 2L, length(terms),
           dimnames = list(NULL, terms))
  }
  mimic <- function(alpha, covariates, on = NULL, direct = 0) {
    fmr_named_part(vars, "factor_1", covariates, nu = nu, lambda = lambda, theta = theta,
                   alpha = alpha, psi = 1, gamma = on,
                   kappa = if (length(covariates) == 2L) rbind(0, 0, c(0, direct), 0, 0, 0))
  }
  sem <- function(alpha, slope) {
    fmr_named_part(vars, two, nu = nu, lambda = simple, theta = rep(0.3, 6L), alpha = alpha,
                   psi = diag(c(1, 0.8)), beta = rbind(c(0, 0), c(slope, 0)))
  }
  both <- c("x1", "x2")
  structural_designs <- list(
    covariate = structural(
      "FMM-2E with a membership covariate (c on x)",
      list(mimic(0, "x1"), mimic(2.5, "x1")), membership(-0.2, 0.9), "x1", "x1",
      list(intercepts = "equal", profile_covariates = "x1")),
    mimic = structural(
      "MIMIC factor mixture: f on x1 and x2, y3 on x2, c on x1",
      list(mimic(0, both, c(0.5, 0.3), 0.4), mimic(2.5, both, c(0.5, 0.3), 0.4)),
      membership(-0.2, 0.9), both, "x1",
      list(intercepts = "equal", profile_covariates = "x1",
           factor_regressions = "factor_1 ~ x1 + x2", direct_effects = "y3 ~ x2"),
      # Four starts end at a local maximum in about one replicate in fifty,
      # twelve in one in a hundred: the default of fmm().
      n_starts = 30),
    sem = structural(
      "structural equation mixture, f2 on f1 by profile (User's Guide 7.20)",
      list(sem(c(0, 0), 0.4), sem(c(-1.5, 2.5), -0.5)), membership(0.3), character(),
      character(),
      list(n_factors = list(f1 = vars[1:3], f2 = vars[4:6]), intercepts = "equal",
           factor_regressions = list("f2 ~ f1" = "varying"))))

  # One factor of categorical indicators: coef() and vcov().
  items <- paste0("u", 1:8)
  columns <- function(thresholds) {
    lapply(seq_len(ncol(thresholds)), function(item) thresholds[, item, drop = FALSE])
  }
  categorical <- function(label, vars, family, ordinal_model, parameters, arguments) {
    list(label = label, family = "categorical",
         sizes = if (identical(family[[1L]], "ordinal")) c(500L, 1000L) else c(500L, 1500L),
         replicates = if (identical(family[[1L]], "ordinal")) c(100L, 50L) else c(200L, 100L),
         draw = function(n, seed) {
           fmr_simulate_categorical(n, parameters, vars, family, ordinal_model, seed = seed)
         },
         fit = function(data) {
           do.call(fmm, c(list(data = data, vars = vars, n_profiles = 2, n_starts = 2,
                               n_screen = 8, seed = 1), arguments))
         },
         rows = fmv_rows_coef,
         truth = function(rows, order) {
           fmr_categorical_truth(parameters, vars, family, rows$key, order)
         },
         canonical = function(rows, order) fmv_generating_names(rows$key, order),
         flip = "^logit\\.g1$",
         orders = fmr_orders(2L), assigned = assigned, converged = converged,
         covers = c("fmm()", "coef.latents_fmm_categorical()",
                    "vcov.latents_fmm_categorical()"))
  }
  binary_thresholds <- columns(rbind(c(1.5, 1.8, 1.7, 1.3, -1.5, -1.6, -1.5, -1.6),
                                     c(-1.5, -1.6, -1.4, -1.5, 1.5, 1.4, 1.4, 1.3)))
  ordinal_items <- paste0("o", 1:6)
  # Three thresholds per item; the profiles differ by which half of the items
  # is the easier one.
  ordinal_thresholds <- lapply(seq_len(6L), function(item) {
    base <- c(-1.2, 0, 1.2) + c(-0.4, -0.2, 0, 0.2, 0.4, 0)[[item]]
    side <- if (item <= 3L) 1 else -1
    rbind(base + side, base - side)
  })
  categorical_designs <- list(
    binary_equal = categorical(
      "eight binary items, loadings equal across profiles",
      items, rep("binary", 8L), "adjacent",
      list(logit = c(0, log(0.6 / 0.4)), thresholds = binary_thresholds,
           loadings = rbind(c(1, 1.2, 1.3, 0.9, 0.7, 0.8, 1.1, 1), c(1, 1.2, 1.3, 0.9, 0.7, 0.8, 1.1, 1)),
           means = c(0, 0), variances = c(1, 1)),
      list(loadings = "equal", categorical = items)),
    binary_varying = categorical(
      "eight binary items, loadings and factor variance by profile (mixture IRT)",
      items, rep("binary", 8L), "adjacent",
      list(logit = c(0, 0), thresholds = binary_thresholds,
           loadings = rbind(c(1, 1.2, 1.3, 0.9, 0.7, 0.6, 0.6, 0.7),
                            c(1, 0.5, 0.4, 0.4, 0.9, 0.9, 1, 0.8)),
           means = c(0, 0), variances = c(2.2, 2.8)),
      list(loadings = "varying", factor_variances = "varying", categorical = items)),
    binary_rasch = categorical(
      "eight binary items, mixed Rasch model",
      items, rep("binary", 8L), "adjacent",
      list(logit = c(0, log(0.6 / 0.4)),
           thresholds = columns(rbind(c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2),
                                      c(2, 1.5, 1, 0.5, 0, -0.5, -1, -1.5))),
           loadings = matrix(1, 2L, 8L), means = c(0, 0), variances = c(1.5, 0.8)),
      list(loadings = "rasch", factor_variances = "varying", categorical = items)),
    ordinal_equal = categorical(
      "six four-category items, cumulative logit, loadings equal across profiles",
      ordinal_items, rep("ordinal", 6L), "cumulative",
      list(logit = c(0, log(0.6 / 0.4)), thresholds = ordinal_thresholds,
           loadings = rbind(c(1, 1.2, 0.9, 0.8, 1.1, 1), c(1, 1.2, 0.9, 0.8, 1.1, 1)),
           means = c(0, 0), variances = c(1, 1)),
      list(loadings = "equal", ordinal = ordinal_items, ordinal_model = "cumulative")),
    ordinal_rasch = categorical(
      "six four-category items, adjacent categories, mixed partial credit model",
      ordinal_items, rep("ordinal", 6L), "adjacent",
      list(logit = c(0, log(0.6 / 0.4)), thresholds = ordinal_thresholds,
           loadings = matrix(1, 2L, 6L), means = c(0, 0), variances = c(1.2, 0.7)),
      list(loadings = "rasch", factor_variances = "varying", ordinal = ordinal_items)))

  # Two-level factor mixtures of continuous indicators: coef() and vcov().
  two_level <- function(design, label, sizes, n_starts = 4) {
    indicators <- sprintf("y%d", seq_along(design$parameters$within))
    groups <- if (design$model$cluster_factor) list(1L) else fmr_orders(2L)
    list(label = label, family = "two_level", sizes = sizes, replicates = c(100L, 100L),
         draw = function(n, seed) {
           fmr_simulate_two_level(design$parameters, n, design$cluster_size, seed = seed)
         },
         fit = function(data) {
           do.call(fmm, c(list(data, indicators, n_profiles = 2, cluster = "cluster", seed = 1),
                          utils::modifyList(design$arguments, list(n_starts = n_starts))))
         },
         rows = fmv_rows_coef,
         truth = function(rows, order) {
           fmr_two_level_truth(design$parameters, indicators, design$model, order$profiles,
                               order$groups)
         },
         orders = do.call(c, lapply(fmr_orders(2L), function(profiles) {
           lapply(groups, function(group) list(profiles = profiles, groups = group))
         })),
         canonical = function(rows, order) {
           fmv_generating_names(fmv_generating_names(rows$key, order$profiles), order$groups,
                                "group_class_", "cluster_class_g")
         },
         flip = c("^logit\\.g1$", "^logit\\.cluster_class_g1$", "^factor_mean\\.g1$"),
         rename = "^logit_effect\\.g1$",
         assigned = assigned, converged = converged,
         covers = c("fmm()", "coef.latents_fmm_two_level()", "vcov.latents_fmm_two_level()"))
  }
  level2 <- fmr_two_level_designs()
  two_level_designs <- list(
    cluster_factor_equal = two_level(
      level2$factor_equal, "cluster factor, equal intercepts, clusters of 10", c(50L, 150L)),
    cluster_factor_varying = two_level(
      level2$factor_varying,
      "cluster factor, intercepts and factor variance by profile, clusters of 10",
      c(50L, 150L)),
    cluster_classes = two_level(
      level2$classes_continuous, "two classes of clusters, clusters of 12", c(50L, 150L),
      # Four starts end at a local maximum in about one replicate in twenty-five.
      n_starts = 20))
  c(profile_designs, structural_designs, categorical_designs, two_level_designs)
}
