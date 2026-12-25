# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Factor mixtures with heavy tails and skews, fmm(distribution = "t",
# "skew_normal", "skew_t"), against Mplus 9.1.1 DISTRIBUTION = TDISTRIBUTION,
# SKEWNORMAL and SKEWT under TYPE = MIXTURE (fixtures/fmm-skew-t-mplus.json,
# written by fixtures/make-fmm-skew-t.R from the runs of the fmm-skew-t kit):
#
#   c1  Mplus's default factor mixture (FMM-2E), skew-t, skew of the factor
#   c2  mixture of factor analysers CCU, skew-t, skews of the residuals, one df
#   c3  FMM-2, skew-normal, skew of the factor
#   c4  mixture of factor analysers UUU, t, a df per class
#   c5  mixture of factor analysers CUU, skew-t, skew of the factor, one df
#   c6  CCU, skew-normal residuals, a covariate of the class
#   c7  FMM-2E, t, 12% of the values missing
#   c8  FMM-3, skew-t, skew of the factor, df fixed at 6
#   c9  c2 with the sandwich errors of MLR
#   c10 c1 on a data set whose classes are skewed away from each other
#
# The classes of c1's data are skewed towards each other: its best solutions
# are one class of most rows and a small one, which no start from the normal
# fit's profiles reaches (the starts from splits of the rows do).
#
# Mplus's model (TECH1): within class c the indicators follow the restricted
# multivariate skew-t distribution with location NU + LAMBDA ALPHA, scale
# LAMBDA PSI LAMBDA' + THETA, skew LAMBDA SKEW(F) + SKEW(Y) and DF degrees of
# freedom. Its estimates and standard errors have eight significant digits
# (SAVEDATA: RESULTS). Mplus fixes the first loading at one or the factor
# variance at one, and its last class is the reference of the factor means
# and class logits; fmm() identifies the same models in its own way. Every
# Mplus parameter is therefore computed from fmm()'s coefficients
# (`fst_cells()`), and its standard error by the delta method from fmm()'s
# covariance matrix.

fst_fixture <- reference_fixture(file.path("fixtures", "fmm-skew-t-mplus.json"))
fst_cases <- jsonlite::fromJSON(file.path("fixtures", "fmm-skew-t-mplus.json"))$cases
fst_vars <- paste0("y", 1:4)
fst_covers <- c("fmm()", "logLik.latents_fmm_structural()")
fst_short <- function(name) sub("-.*$", "", name)
fst_data <- lapply(stats::setNames(nm = names(fst_cases)), \(name) {
  utils::read.csv(reference_data(file.path(fst_cases[[name]]$data)))
})
fst_fits <- lapply(stats::setNames(nm = names(fst_cases)), \(name) {
  quietly(do.call(fmm, c(list(fst_data[[name]], fst_vars, n_profiles = 2, seed = 1),
                         fst_cases[[name]]$arguments)))
})

# ---- Mplus's parameters ------------------------------------------------------

# The free parameters of a case, one row each (a parameter held equal across
# classes is listed in TECH1 once per class).
fst_free <- function(name) {
  cells <- fst_cases[[name]]$parameters
  cells[!duplicated(cells$number), ]
}
fst_key <- function(cells) {
  trimws(sprintf("%s[%s] %s %s", cells$matrix, ifelse(is.na(cells$class), "", cells$class),
                 cells$row, cells$col))
}
# The degrees of freedom a case fixes: none (Inf) for the skew-normal.
fst_fixed_df <- function(name) {
  arguments <- fst_cases[[name]]$arguments
  if (identical(arguments$distribution, "skew_normal")) Inf else
    if (is.numeric(arguments$df)) arguments$df else NA_real_
}
# Mplus's matrices of each class from the values of its free parameters
# (`values[number]`); what TECH1 does not number is fixed: the first loading at
# one when it is not free, the factor variance at one when it is not free, the
# other factor means and skews at zero.
fst_matrices <- function(values, name) {
  cells <- fst_cases[[name]]$parameters
  take <- function(matrix, class, col, fixed) {
    at <- which(cells$matrix == matrix & cells$class %in% class & cells$col == col)
    if (length(at)) values[[cells$number[[at[[1L]]]]]] else fixed
  }
  lapply(1:2, function(class) {
    list(nu = vapply(toupper(fst_vars), \(v) take("NU", class, v, 0), numeric(1)),
         lambda = vapply(toupper(fst_vars), \(v) {
           at <- which(cells$matrix == "LAMBDA" & cells$class == class & cells$row == v)
           if (length(at)) values[[cells$number[[at[[1L]]]]]] else 1
         }, numeric(1)),
         theta = vapply(toupper(fst_vars), \(v) take("THETA", class, v, NA_real_), numeric(1)),
         alpha = take("ALPHA", class, "F", 0), psi = take("PSI", class, "F", 1),
         skew_factor = take("SKEW", class, "F", 0),
         skew = vapply(toupper(fst_vars), \(v) take("SKEW", class, v, 0), numeric(1)),
         df = take("DF", class, "DF", fst_fixed_df(name)))
  })
}

# The log density of the restricted multivariate skew-t distribution, written
# from Asparouhov and Muthen (2016), equation 2 and the density below it
# (the form of Azzalini and Capitanio 2003): with Omega = scale + skew skew',
# c = y - location, D = c' Omega^-1 c, q = c' Omega^-1 skew and
# r = skew' Omega^-1 skew,
#   2 t_p(c; Omega, df) T_{df + p}(q / sqrt(1 - r) * sqrt((df + p) / (df + D))).
# Infinite df give the skew-normal density, no skew the t or normal one.
fst_log_density <- function(y, location, scale, skew, df) {
  p <- ncol(y)
  centred <- t(y) - location
  omega <- scale + tcrossprod(skew)
  root <- chol(omega)
  distance <- colSums(backsolve(root, centred, transpose = TRUE)^2)
  solved <- chol2inv(root) %*% skew
  argument <- drop(crossprod(centred, solved)) / sqrt(1 - sum(skew * solved))
  log_det <- sum(log(diag(root)))
  if (is.infinite(df)) {
    return(log(2) - p / 2 * log(2 * pi) - log_det - distance / 2 +
             stats::pnorm(argument, log.p = TRUE))
  }
  log(2) + lgamma((df + p) / 2) - lgamma(df / 2) - p / 2 * log(df * pi) - log_det -
    (df + p) / 2 * log1p(distance / df) +
    stats::pt(argument * sqrt((df + p) / (df + distance)), df + p, log.p = TRUE)
}
# The log likelihood of a case at the values of Mplus's free parameters, from
# the definition: the classes' densities mixed with the class probabilities
# (a logit of the covariate in c6). A row with missing indicators contributes
# the density of the ones observed, which is the same distribution of fewer
# variables.
fst_log_likelihood <- function(values, name) {
  cells <- fst_cases[[name]]$parameters
  data <- fst_data[[name]]
  y <- as.matrix(data[fst_vars])
  classes <- fst_matrices(values, name)
  logit <- values[[cells$number[[which(cells$matrix == "ALPHA(C)")]]]]
  slope <- which(cells$matrix == "GAMMA(C)")
  if (length(slope)) logit <- logit + values[[cells$number[[slope]]]] * data$x
  log_prior <- cbind(stats::plogis(logit, log.p = TRUE),
                     stats::plogis(-logit, log.p = TRUE))
  log_prior <- log_prior[rep_len(seq_len(nrow(log_prior)), nrow(y)), , drop = FALSE]
  pattern <- apply(!is.na(y), 1L, \(seen) paste(which(seen), collapse = " "))
  joint <- matrix(NA_real_, nrow(y), 2L)
  for (rows in split(seq_len(nrow(y)), pattern)) {
    seen <- which(!is.na(y[rows[[1L]], ]))
    for (class in 1:2) {
      m <- classes[[class]]
      joint[rows, class] <- log_prior[rows, class] + fst_log_density(
        y[rows, seen, drop = FALSE], (m$nu + m$lambda * m$alpha)[seen],
        (m$psi * tcrossprod(m$lambda) + diag(m$theta))[seen, seen, drop = FALSE],
        (m$lambda * m$skew_factor + m$skew)[seen], m$df)
    }
  }
  peak <- pmax(joint[, 1L], joint[, 2L])
  sum(peak + log(rowSums(exp(joint - peak))))
}
# Standard errors from the definition: the inverse of minus the numerical
# Hessian (numDeriv) of that log likelihood.
fst_hessian_errors <- function(values, name) {
  hessian <- numDeriv::hessian(fst_log_likelihood, values, name = name)
  sqrt(diag(solve(-hessian)))
}

# ---- fmm()'s coefficients as Mplus's parameters -----------------------------

# Mplus's free parameters as functions of fmm()'s coefficients. `order[c]` is
# the profile that is Mplus's class c. Mplus's factor is fmm()'s times a
# constant: the first loading, where Mplus fixes its first loading at one, and
# otherwise the factor's standard deviation with the sign that makes the
# first loading positive (fst_sign() gives Mplus's own values that sign).
fst_cells <- function(theta, spec, name, order) {
  cells <- fst_free(name)
  unpacked <- latents:::.fms_unpack(theta, spec)
  parts <- unpacked$profiles[order]
  logit <- unpacked$logit[order, , drop = FALSE]
  marker <- !any(cells$matrix == "LAMBDA" & cells$row == "Y1")
  free_mean <- any(cells$matrix == "ALPHA")
  last <- parts[[2L]]
  unit <- function(part) {
    if (marker) part$lambda[1L, 1L] else
      sign(part$lambda[1L, 1L]) / sqrt(part$psi[1L, 1L])
  }
  vapply(seq_len(nrow(cells)), function(i) {
    matrix <- cells$matrix[[i]]
    if (matrix == "ALPHA(C)") return(logit[1L, 1L] - logit[2L, 1L])
    if (matrix == "GAMMA(C)") return(logit[1L, 2L] - logit[2L, 2L])
    part <- parts[[cells$class[[i]]]]
    variable <- match(c(cells$row[[i]], cells$col[[i]]), toupper(fst_vars))
    switch(matrix,
      NU = if (free_mean) last$nu[[variable[[2L]]]] +
        last$lambda[variable[[2L]], 1L] * last$alpha[[1L]] else part$mu[[variable[[2L]]]],
      LAMBDA = part$lambda[variable[[1L]], 1L] / unit(part),
      THETA = part$theta[[variable[[1L]]]],
      ALPHA = (part$alpha[[1L]] - last$alpha[[1L]]) * unit(part),
      PSI = part$psi[1L, 1L] * unit(part)^2,
      SKEW = if (is.na(variable[[2L]])) part$skew_factor[[1L]] * unit(part) else
        part$skew_indicator[[variable[[2L]]]],
      DF = part$df,
      stop("an unknown matrix of TECH1: ", matrix))
  }, numeric(1))
}
# Mplus's values with the first loading of each class positive: a factor
# with variance one is determined up to its sign, which the loadings and the
# factor's skew of that class carry.
fst_sign <- function(name, estimate) {
  cells <- fst_free(name)
  all_cells <- fst_cases[[name]]$parameters
  for (class in 1:2) {
    first <- which(all_cells$matrix == "LAMBDA" & all_cells$class == class &
                     all_cells$row == "Y1")
    if (length(first) == 0L || all_cells$estimate[[first]] > 0) next
    numbers <- all_cells$number[all_cells$class %in% class &
                                  (all_cells$matrix == "LAMBDA" |
                                     (all_cells$matrix == "SKEW" & all_cells$col == "F"))]
    flip <- cells$number %in% numbers
    estimate[flip] <- -estimate[flip]
  }
  estimate
}
# The comparison of a case: Mplus's estimates and errors beside fmm()'s, the
# classes paired in the order that agrees (the numbering of classes is
# arbitrary in both programs).
fst_compared <- lapply(stats::setNames(nm = names(fst_cases)), \(name) {
  fit <- fst_fits[[name]]
  cells <- fst_free(name)
  mplus <- fst_sign(name, cells$estimate)
  orders <- list(1:2, 2:1)
  found <- lapply(orders, \(order) fst_cells(fit$coefficients, fit$spec, name, order))
  order <- orders[[which.min(vapply(found, \(values) max(abs(values - mplus)), numeric(1)))]]
  covariance <- latents:::.fms_covariance(fit, fst_cases[[name]]$vcov_type)
  wald <- latents:::.fms_wald(\(theta) fst_cells(theta, fit$spec, name, order), fit,
                              covariance, 0.95)
  list(order = order,
       ours = data.frame(parameter = fst_key(cells), estimate = wald$estimate,
                         se = wald$standard_error),
       mplus = data.frame(parameter = fst_key(cells), estimate = mplus, se = cells$se),
       # fmm()'s estimates in Mplus's parameters, by TECH1's number, for the
       # likelihood written above.
       values = local({
         values <- numeric(max(cells$number))
         values[cells$number] <- wald$estimate
         values
       }))
})
fst_table <- function(column, side) {
  do.call(rbind, lapply(names(fst_cases), \(name) {
    table <- fst_compared[[name]][[side]]
    data.frame(parameter = paste(fst_short(name), table$parameter), value = table[[column]])
  }))
}
fst_mplus_values <- function(name) {
  cells <- fst_free(name)
  values <- numeric(max(cells$number))
  values[cells$number] <- cells$estimate
  values
}

# ---- Mplus ------------------------------------------------------------------

test_that("Mplus's model is the restricted skew-t factor mixture written here", {
  # Not a comparison of fmm(): the likelihood written in this file, at Mplus's
  # own estimates, is Mplus's log likelihood. It settles what Mplus's
  # parameters are before fmm() is compared with them.
  at_mplus <- vapply(names(fst_cases), \(name) fst_log_likelihood(fst_mplus_values(name), name),
                     numeric(1))
  mplus <- vapply(fst_cases, `[[`, numeric(1), "log_likelihood")
  # Eight significant digits of the estimates and of the log likelihood.
  expect_lt(max(abs(at_mplus - mplus) / abs(mplus)), 1e-7)
})

test_that("fmm() counts Mplus's parameters and ends at Mplus's log likelihood", {
  ours <- data.frame(
    case = fst_short(names(fst_cases)),
    n_parameters = vapply(fst_fits, \(fit) as.integer(attr(logLik(fit), "df")), integer(1)),
    log_likelihood = vapply(fst_fits, \(fit) as.numeric(logLik(fit)), numeric(1)),
    row.names = NULL)
  mplus <- data.frame(
    case = fst_short(names(fst_cases)),
    n_parameters = vapply(fst_cases, `[[`, integer(1), "n_parameters"),
    log_likelihood = vapply(fst_cases, `[[`, numeric(1), "log_likelihood"), row.names = NULL)
  expect_reference(ours[c("case", "n_parameters")], mplus[c("case", "n_parameters")],
                   reference = fst_fixture, covers = fst_covers,
                   quantity = "number of free parameters, t, skew-normal and skew-t factor mixtures",
                   tolerance = 0, key = "case")
  # Mplus's value has eight significant digits (SAVEDATA: RESULTS).
  expect_reference(ours[c("case", "log_likelihood")], mplus[c("case", "log_likelihood")],
                   reference = fst_fixture, covers = fst_covers,
                   quantity = "log likelihood at the maximum, default search against STARTS = 80 20",
                   tolerance = 1e-7, measure = "relative", key = "case",
                   note = "Mplus's value has eight significant digits (SAVEDATA: RESULTS).")
  expect_true(all(vapply(fst_fits, \(fit) isTRUE(fit$converged), logical(1))))
})

test_that("fmm()'s estimates are Mplus's: loadings, variances, skews, degrees of freedom", {
  # Mplus stops at MCONVERGENCE = 1e-7 on the derivatives; its estimates are
  # within about 1e-5 of the maximum (the degrees of freedom, whose
  # likelihood is flat, within 1e-3 of their value).
  expect_reference(fst_table("estimate", "ours"), fst_table("estimate", "mplus"),
                   reference = fst_fixture, covers = "fmm()",
                   quantity = "every free parameter in Mplus's parameterization (TECH1)",
                   tolerance = 1e-3, measure = "scaled", key = "parameter",
                   note = paste("Computed from fmm()'s coefficients: Mplus fixes the first loading",
                                "or the factor variance at one and takes its last class as reference."))
})

test_that("fmm()'s standard errors are Mplus's: observed information (ML) and sandwich (MLR)", {
  # Errors of the same parameters by the delta method. Mplus's observed
  # information is a numerical second derivative: its errors carry about
  # three digits.
  expect_reference(fst_table("se", "ours"), fst_table("se", "mplus"),
                   reference = fst_fixture, covers = c("fmm()", "vcov.latents_fmm_structural()"),
                   quantity = "standard error of every free parameter in Mplus's parameterization",
                   tolerance = 2e-3, measure = "scaled", key = "parameter",
                   note = "ESTIMATOR = ML (observed information) in c1 to c8, MLR (sandwich) in c9.")
})

# ---- an independent likelihood ----------------------------------------------

test_that("the log likelihood of each fit is the density's definition summed over the rows", {
  # The likelihood written in this file from the density, in Mplus's
  # parameters, at fmm()'s estimates: none of the package's code.
  hand <- vapply(names(fst_cases), \(name) fst_log_likelihood(fst_compared[[name]]$values, name),
                 numeric(1))
  ours <- vapply(fst_fits, \(fit) as.numeric(logLik(fit)), numeric(1))
  expect_reference(unname(ours), unname(hand),
                   reference = "independent: the restricted skew-t density written in the test, mixed over the classes",
                   covers = fst_covers, quantity = "log likelihood at fmm()'s estimates",
                   tolerance = 1e-8, measure = "relative", key = fst_short(names(fst_cases)))
})

test_that("the standard errors are those of the numerical Hessian of that likelihood", {
  # numDeriv's Hessian of the hand likelihood in Mplus's parameters, at fmm()'s
  # estimates; fmm() differences its analytic gradient in its own parameters
  # and reaches these by the delta method. c1 (skew of the factor, a df per
  # class), c2 (skews of the residuals, one df), c6 (a covariate), c7
  # (missing values).
  chosen <- names(fst_cases)[fst_short(names(fst_cases)) %in% c("c1", "c2", "c6", "c7")]
  hand <- do.call(rbind, lapply(chosen, \(name) {
    cells <- fst_free(name)
    errors <- fst_hessian_errors(fst_compared[[name]]$values, name)
    data.frame(parameter = paste(fst_short(name), fst_key(cells)), value = errors[cells$number])
  }))
  ours <- fst_table("se", "ours")
  ours <- ours[match(hand$parameter, ours$parameter), ]
  # A numerical Hessian by Richardson extrapolation: about six digits.
  expect_reference(ours, hand,
                   reference = "independent: numDeriv Hessian of the restricted skew-t mixture likelihood written in the test",
                   covers = c("fmm()", "vcov.latents_fmm_structural()"),
                   quantity = "standard error of every free parameter, observed information",
                   tolerance = 1e-5, measure = "scaled", key = "parameter")
})

# ---- the tables --------------------------------------------------------------

test_that("the skews and degrees of freedom of get_results() are the coefficients' own", {
  name <- names(fst_cases)[fst_short(names(fst_cases)) == "c1"]
  fit <- fst_fits[[name]]
  compared <- fst_compared[[name]]
  parts <- latents:::.fms_unpack(fit$coefficients, fit$spec)$profiles
  skews <- get_results(fit, "skews")
  df <- get_results(fit, "degrees_of_freedom")
  expect_equal(skews$skew, vapply(parts, \(part) part$skew_factor[[1L]], numeric(1)),
               tolerance = 1e-10)
  expect_equal(df$df, vapply(parts, `[[`, numeric(1), "df"), tolerance = 1e-10)
  expect_true(all(df$estimated) && !any(df$at_bound))
  # The degrees of freedom and their errors are Mplus's (the skew of the
  # factor is in fmm()'s unit: the factor has variance one).
  mplus <- compared$mplus[grepl("^DF", compared$mplus$parameter), ]
  expect_reference(data.frame(parameter = mplus$parameter,
                              df = df$df[compared$order], se = df$standard_error[compared$order]),
                   data.frame(parameter = mplus$parameter, df = mplus$estimate, se = mplus$se),
                   reference = fst_fixture, covers = "get_results.latents_fmm_structural()",
                   quantity = "degrees of freedom of each class and their standard errors, c1",
                   tolerance = 2e-3, measure = "scaled", key = "parameter",
                   note = "Mplus's observed information is numerical: about three digits.")
})

# ---- recovery ------------------------------------------------------------------

# Two classes, one factor, four indicators; the factor of each class is
# skew-t: location `alpha`, scale 1, skew `skew`, `df` degrees of freedom. The
# skews point away from the other class: two classes skewed towards each other
# are also fitted by other pairs of skewed classes, and the parameters that
# generated them are then not the only maximum to recover.
fst_truth <- list(share = c(0.45, 0.55), nu = c(0, 0.5, -0.5, 1), lambda = c(1, 0.8, 0.7, 0.9),
                  theta = c(0.5, 0.4, 0.6, 0.5), alpha = c(0, 3.5), skew = c(-1.5, 1.2),
                  df = c(5, 12))
fst_draw <- function(seed, n = 3000) {
  set.seed(seed)
  class <- 2L - (stats::runif(n) < fst_truth$share[[1L]])
  w <- stats::rgamma(n, fst_truth$df[class] / 2, fst_truth$df[class] / 2)
  u <- abs(stats::rnorm(n))
  factor <- fst_truth$alpha[class] + fst_truth$skew[class] * u / sqrt(w) + stats::rnorm(n) / sqrt(w)
  y <- rep(fst_truth$nu, each = n) + outer(factor, fst_truth$lambda) +
    matrix(stats::rnorm(n * 4), n) %*% diag(sqrt(fst_truth$theta)) / sqrt(w)
  colnames(y) <- fst_vars
  as.data.frame(y)
}

# The model's parameters from fmm()'s coefficients, the profiles in the order
# of the truth (by their location) and the factor in the unit of the truth
# (variance one, positive loadings).
fst_recovered <- function(theta, spec) {
  parts <- latents:::.fms_unpack(theta, spec)$profiles
  parts <- parts[order(vapply(parts, \(part) part$mu[[1L]], numeric(1)))]
  first <- parts[[1L]]
  unit <- \(part) sign(part$lambda[1L, 1L]) / sqrt(part$psi[1L, 1L])
  c(lambda = first$lambda[, 1L] / unit(first), theta = first$theta,
    skew = vapply(parts, \(part) part$skew_factor[[1L]] * unit(part), numeric(1)),
    separation = parts[[2L]]$mu[[1L]] - first$mu[[1L]],
    log_df = log(vapply(parts, `[[`, numeric(1), "df")))
}

test_that("fmm(distribution = \"skew_t\") recovers the parameters that generated the data", {
  n <- 3000L
  truth <- c(lambda = fst_truth$lambda, theta = fst_truth$theta, skew = fst_truth$skew,
             separation = diff(fst_truth$alpha) * fst_truth$lambda[[1L]],
             log_df = log(fst_truth$df))
  invisible(lapply(c(701L, 702L, 703L), \(seed) {
    fit <- quietly(fmm(fst_draw(seed, n), fst_vars, n_profiles = 2, intercepts = "equal",
                       distribution = "skew_t", seed = 1))
    expect_true(isTRUE(fit$converged))
    expect_false(isTRUE(fit$boundary))
    wald <- latents:::.fms_wald(\(theta) fst_recovered(theta, fit$spec), fit,
                                latents:::.fms_covariance(fit, "observed"), 0.95)
    invisible(lapply(seq_along(truth), \(i) {
      expect_reference(wald$estimate[[i]], truth[[i]],
                       reference = "independent: recovery of the parameters of a skew-t factor mixture drawn in base R",
                       covers = "fmm()",
                       quantity = sprintf("skew-t factor, two classes, n = %d, seed %d: %s", n, seed,
                                          names(truth)[[i]]),
                       tolerance = 4 * wald$standard_error[[i]], measure = "absolute",
                       note = paste("Four standard errors of the estimate (observed information, delta method);",
                                    "the rule was fixed before the run."))
    }))
  }))
})
