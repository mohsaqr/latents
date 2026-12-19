# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Stratified designs and the finite population correction,
# multilpa(strata =, fpc =) and lpa(strata =, fpc =). test-survey-design.R
# holds the comparisons with Mplus and with the survey package. Here, on the
# same two datasets and four cases:
#   Latent GOLD 6.1   its survey options (stratumid, psuid, samplingweight
#                     with rescale, populationsize), whose standard errors
#                     are the linearization ones;
#                     fixtures/make-survey-design-latentgold.R.
#   independent code  the sandwich H^-1 M H^-1 written from its definition in
#                     base R at the fit's estimates: H the derivative of the
#                     weighted total score, M the stratified between-unit
#                     variance of the unit scores with the finite population
#                     correction (Wolter 2007, Introduction to Variance
#                     Estimation, ch. 6).
# Tolerances. Latent GOLD: its log likelihood is written in full, and the two
# maxima of one likelihood agree to rounding (1e-9 relative). Both programs
# stop on the likelihood, and along its flat directions the estimates differ
# by about 1e-6 (as against Mplus in test-survey-design.R): estimates at 1e-5,
# standard errors, which move with them, at 5e-6. Independent code: the same
# estimates on both sides, analytic scores, and a central difference of them
# for H on each side: 1e-6 relative.

survey_latentgold <- reference_fixture("fixtures/survey-design-latentgold.json")
clustered <- utils::read.csv(reference_data("data/strata-clustered.csv"))
rows <- utils::read.csv(reference_data("data/strata-rows.csv"))
indicators <- c("y1", "y2", "y3")
survey_cases <- survey_latentgold$cases

fit_case <- function(case) {
  data <- if (identical(case$data, "strata-rows.csv")) rows else clustered
  arguments <- list(data = data, vars = indicators, n_profiles = case$n_profiles,
                    model = "VVI", strata = "stratum",
                    fpc = if (is.na(case$fpc)) NULL else case$fpc,
                    weights = if (is.na(case$weights)) NULL else case$weights,
                    n_starts = 20L, seed = 1L, tol = 1e-12, max_iter = 5000L)
  if (is.na(case$id)) do.call(lpa, arguments) else
    do.call(multilpa, c(arguments, list(id = case$id, n_group_classes = 1L)))
}
survey_fits <- local({
  cache <- new.env()
  function(case) {
    if (is.null(cache[[case$case]])) cache[[case$case]] <- fit_case(case)
    cache[[case$case]]
  }
})
# The fit's means, variances and profile sizes with their errors, one row each.
fit_values <- function(fit) {
  inference <- as.data.frame(parameter_inference(fit))
  moments <- subset(inference, parameter %in% c("mean", "variance"))
  sizes <- subset(inference, parameter == "probability" & level == "profile")
  data.frame(parameter = c(moments$parameter, sizes$parameter),
             class = as.integer(sub("profile_", "", c(moments$outcome, sizes$outcome))),
             indicator = c(moments$term, rep(NA_character_, nrow(sizes))),
             estimate = c(moments$estimate, sizes$estimate),
             standard_error = c(moments$standard_error, sizes$standard_error))
}
value_key <- function(table) {
  paste(table$parameter, table$class, ifelse(is.na(table$indicator), "", table$indicator))
}
covers_of <- function(case) {
  c(if (is.na(case$id)) "lpa()" else "multilpa()", "parameter_inference()")
}

test_that("strata, clusters, weights and the finite population correction reproduce Latent GOLD", {
  invisible(lapply(seq_len(nrow(survey_cases)), \(i) {
    case <- survey_cases[i, ]
    fit <- survey_fits(case)
    ours <- fit_values(fit)
    theirs <- survey_latentgold$values[survey_latentgold$values$case == case$case, ]
    # Latent GOLD's classes numbered as the fit's, by the mean of y1.
    ours_y1 <- subset(ours, parameter == "mean" & indicator == "y1")
    theirs_y1 <- subset(theirs, parameter == "mean" & indicator == "y1")
    order <- vapply(theirs_y1$estimate,
                    \(value) ours_y1$class[which.min(abs(ours_y1$estimate - value))], integer(1))
    expect_false(anyDuplicated(order) > 0L)
    theirs$class <- order[match(theirs$class, theirs_y1$class)]
    # A one-class model has no profile size to estimate.
    ours <- ours[match(value_key(theirs), value_key(ours)), ]
    expect_false(anyNA(ours$estimate))
    labels <- paste(case$case, value_key(theirs))
    expect_reference(ours$estimate, theirs$estimate, reference = survey_latentgold,
                     covers = covers_of(case), tolerance = 1e-5, key = labels,
                     quantity = "estimates under a stratified design")
    expect_reference(ours$standard_error, theirs$standard_error, reference = survey_latentgold,
                     covers = covers_of(case), tolerance = 5e-6, key = labels,
                     quantity = paste("design-based standard errors: strata, clusters, weights,",
                                      "finite population correction"))
    statistics <- survey_latentgold$fit[survey_latentgold$fit$case == case$case, ]
    expect_reference(fit$log_likelihood, statistics$log_likelihood, reference = survey_latentgold,
                     covers = covers_of(case)[[1L]], tolerance = 1e-9, measure = "relative",
                     key = case$case, quantity = "pseudo log likelihood, weights rescaled to the sample size")
  }))
})

# ---- independent code: the design-based sandwich --------------------------------

# theta: K - 1 logits of the profile sizes (the last profile the reference),
# then the means, profile by profile, then the variances.
mixture_parts <- function(theta, y, n_classes) {
  p <- ncol(y)
  logits <- c(theta[seq_len(n_classes - 1L)], 0)
  sizes <- exp(logits) / sum(exp(logits))
  means <- matrix(theta[n_classes - 1L + seq_len(n_classes * p)], n_classes, p, byrow = TRUE)
  variances <- matrix(theta[n_classes - 1L + n_classes * p + seq_len(n_classes * p)], n_classes, p,
                      byrow = TRUE)
  joint <- vapply(seq_len(n_classes), \(k) {
    sizes[[k]] * exp(rowSums(stats::dnorm(y, rep(means[k, ], each = nrow(y)),
                                         rep(sqrt(variances[k, ]), each = nrow(y)), log = TRUE)))
  }, numeric(nrow(y)))
  joint <- matrix(joint, nrow = nrow(y))
  list(sizes = sizes, means = means, variances = variances, posteriors = joint / rowSums(joint))
}
# Row scores, d log f(y_i) / d theta, from the derivatives of the normal density.
mixture_scores <- function(theta, y, n_classes) {
  parts <- mixture_parts(theta, y, n_classes)
  size_scores <- sweep(parts$posteriors, 2L, parts$sizes, "-")[, -n_classes, drop = FALSE]
  mean_scores <- do.call(cbind, lapply(seq_len(n_classes), \(k) {
    parts$posteriors[, k] * sweep(sweep(y, 2L, parts$means[k, ], "-"), 2L, parts$variances[k, ], "/")
  }))
  variance_scores <- do.call(cbind, lapply(seq_len(n_classes), \(k) {
    centred <- sweep(y, 2L, parts$means[k, ], "-")
    parts$posteriors[, k] * (sweep(centred^2, 2L, parts$variances[k, ]^2, "/") -
                               rep(1 / parts$variances[k, ], each = nrow(y))) / 2
  }))
  unname(cbind(size_scores, mean_scores, variance_scores))
}
design_sandwich <- function(theta, y, n_classes, weights, unit, stratum, fraction) {
  total <- \(value) colSums(weights * mixture_scores(value, y, n_classes))
  hessian <- vapply(seq_along(theta), \(index) {
    step <- 1e-5 * max(1, abs(theta[[index]]))
    shift <- replace(numeric(length(theta)), index, step)
    (total(theta + shift) - total(theta - shift)) / (2 * step)
  }, numeric(length(theta)))
  hessian <- (hessian + t(hessian)) / 2
  unit_scores <- rowsum(weights * mixture_scores(theta, y, n_classes), unit, reorder = FALSE)
  unit_stratum <- stratum[match(rownames(unit_scores), unit)]
  meat <- Reduce(`+`, lapply(unique(unit_stratum), \(h) {
    block <- unit_scores[unit_stratum == h, , drop = FALSE]
    centred <- sweep(block, 2L, colMeans(block), "-")
    (1 - fraction[[as.character(h)]]) * nrow(block) / (nrow(block) - 1) * crossprod(centred)
  }))
  bread <- solve(hessian)
  bread %*% meat %*% bread
}

test_that("the design-based standard errors are the sandwich written from its definition", {
  invisible(lapply(seq_len(nrow(survey_cases)), \(i) {
    case <- survey_cases[i, ]
    data <- if (identical(case$data, "strata-rows.csv")) rows else clustered
    ours <- fit_values(survey_fits(case))
    n_classes <- case$n_profiles
    cell <- \(parameter) {
      rows_of <- ours[ours$parameter == parameter, ]
      rows_of[order(rows_of$class, match(rows_of$indicator, indicators)), ]
    }
    sizes <- cell("probability")
    means <- cell("mean")
    variances <- cell("variance")
    theta <- c(if (n_classes > 1L) log(sizes$estimate[-n_classes] / sizes$estimate[[n_classes]]),
               means$estimate, variances$estimate)
    unit <- if (is.na(case$id)) seq_len(nrow(data)) else data[[case$id]]
    units_per_stratum <- tapply(unit, data$stratum, \(ids) length(unique(ids)))
    # `fpc`: sampling fractions when at most 1, population sizes otherwise.
    stated <- if (is.na(case$fpc)) NULL else tapply(data[[case$fpc]], data$stratum, \(value) value[[1L]])
    fraction <- if (is.null(stated)) 0 * units_per_stratum else
      if (all(stated <= 1)) stated else units_per_stratum / stated
    covariance <- design_sandwich(
      theta, as.matrix(data[indicators]), n_classes,
      weights = if (is.na(case$weights)) rep(1, nrow(data)) else data[[case$weights]],
      unit = unit, stratum = data$stratum, fraction = fraction)
    errors <- sqrt(diag(covariance))
    n_logits <- n_classes - 1L
    n_cells <- n_classes * length(indicators)
    reference <- "independent: stratified sandwich of a Gaussian mixture with finite population correction, base R"
    label <- \(table) paste(case$case, value_key(table))
    expect_reference(means$standard_error, errors[n_logits + seq_len(n_cells)], reference = reference,
                     covers = covers_of(case), tolerance = 1e-6, measure = "relative", key = label(means),
                     quantity = "design-based standard errors of the means")
    expect_reference(variances$standard_error, errors[n_logits + n_cells + seq_len(n_cells)],
                     reference = reference, covers = covers_of(case), tolerance = 1e-6, measure = "relative",
                     key = label(variances), quantity = "design-based standard errors of the variances")
    if (n_classes == 2L) {
      # The delta method from the logit to the two profile sizes.
      p <- sizes$estimate[[1L]]
      expect_reference(sizes$standard_error, rep(p * (1 - p) * errors[[1L]], 2L), reference = reference,
                       covers = covers_of(case), tolerance = 1e-6, measure = "relative", key = label(sizes),
                       quantity = "design-based standard errors of the profile sizes")
    }
  }))
})
