# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The methods of lpa() and lca() fits with known classes: nobs(), summary()
# and predict().
#
# Mplus 9.1.1 KNOWNCLASS runs that save the posterior class probabilities
# (fixtures/known-class-methods-mplus.json, written by
# fixtures/make-known-class-methods.R from the kit
# equivalence/p2-known-class-methods):
#
#   ex721             User's Guide example 7.21 (1000 records, four
#                     indicators, means equal across the known classes,
#                     variances across the latent ones)
#   lpa2m_means       two indicators, y2 missing for 8% (FIML), means equal
#                     across the known classes, variances free
#   lca2_measurement  two three-category items, thresholds equal across the
#                     known classes
#
# Mplus prints three decimals (five for the pattern proportions): half a unit
# of the last place plus 1e-5 (2e-5 for AIC and BIC, twice the log
# likelihood's). It saves the posterior probabilities with ten decimals.
# Mplus's known class `cg` h is the h-th level of the grouping column; its
# latent class is matched to latents' profile by the nearest printed means
# (thresholds).
#
# predict() is compared twice: with Mplus's saved probabilities and most
# likely classes, and with Bayes' rule on the mixture written here in base R
# from the rows of summary()'s tables. The log density has no counterpart in
# Mplus's saved file and is compared with the second only.

mplus_methods <- reference_fixture("fixtures/known-class-methods-mplus.json")
methods_fit <- function(case) mplus_methods$fit[mplus_methods$fit$case == case, ]
methods_rows <- function(case) mplus_methods$parameters[mplus_methods$parameters$case == case, ]

known_controls <- list(n_starts = 20L, seed = 1L, tol = 1e-14, max_iter = 100000L)
known_data <- list(
  ex721 = utils::read.table(reference_data("data/known-class-ex7.21.dat"),
                            col.names = c("g", "y1", "y2", "y3", "y4", "true_cg", "true_c")),
  lpa2m_means = utils::read.table(reference_data("data/known-class-lpa2m.dat"),
                                  col.names = c("g", "y1", "y2"), na.strings = "-999"),
  lca2_measurement = utils::read.table(reference_data("data/known-class-lca2.dat"),
                                       col.names = c("g", "u1", "u2")))
known_vars <- list(ex721 = paste0("y", 1:4), lpa2m_means = c("y1", "y2"),
                   lca2_measurement = c("u1", "u2"))
known_fits <- list(
  ex721 = do.call(lpa, c(list(known_data$ex721, known_vars$ex721, n_profiles = 2L,
                              known_class = "g", invariance = "means", model = "EEI"),
                         known_controls)),
  lpa2m_means = do.call(lpa, c(list(known_data$lpa2m_means, known_vars$lpa2m_means,
                                    n_profiles = 2L, known_class = "g", invariance = "means",
                                    missing = "fiml"), known_controls)),
  lca2_measurement = do.call(lca, c(list(known_data$lca2_measurement,
                                         known_vars$lca2_measurement, n_classes = 2L,
                                         known_class = "g"), known_controls)))
known_cases <- names(known_fits)
continuous_cases <- c("ex721", "lpa2m_means")
half_place <- function(decimals) 0.5 * 10^-decimals

# Mplus's rows of a block as patterns by parameters, and the same of a table
# of summary(); `order` is the latents profile that is Mplus's class 1, 2.
mplus_block <- function(case, block) {
  rows <- methods_rows(case)
  rows <- rows[rows$block == block, ]
  data.frame(cg = rows$cg, c = rows$c, parameter = rows$parameter, estimate = rows$estimate)
}
known_levels <- function(case) sort(unique(known_data[[case]]$g))
summary_tables <- lapply(known_fits, \(fit) summary(fit)$tables)
# The profile that is Mplus's class 1 and the one that is its class 2: the
# order whose first means (first thresholds) are nearest the printed ones.
class_order <- vapply(known_cases, \(case) {
  first <- known_vars[[case]][[1L]]
  if (case %in% continuous_cases) {
    printed <- mplus_block(case, "Means")
    table <- as.data.frame(summary_tables[[case]]$profiles)
    ours <- table$mean[table$indicator == first & table$known_class == known_levels(case)[[1L]]]
  } else {
    printed <- mplus_block(case, "Thresholds")
    table <- as.data.frame(summary_tables[[case]]$responses)
    ours <- table$threshold[table$indicator == first & table$category == 1 &
                              table$known_class == known_levels(case)[[1L]]]
  }
  theirs <- printed$estimate[printed$cg == 1L & printed$parameter == printed$parameter[[1L]]]
  if (sum((ours - theirs)^2) <= sum((rev(ours) - theirs)^2)) 1:2 else 2:1
}, integer(2))

# A table's column for Mplus's rows `cg`, `c` and indicator.
table_values <- function(case, table, column, printed, indicator, extra = NULL) {
  levels <- known_levels(case)
  key <- paste(table$known_class, table$profile, table$indicator)
  if (!is.null(extra)) key <- paste(key, table[[extra$column]])
  wanted <- paste(levels[printed$cg], class_order[printed$c, case], indicator)
  if (!is.null(extra)) wanted <- paste(wanted, extra$value)
  at <- match(wanted, key)
  stopifnot("every Mplus row has a row of the table" = !anyNA(at))
  table[[column]][at]
}

test_that("nobs() is Mplus's number of observations", {
  ours <- vapply(known_fits, \(fit) as.numeric(stats::nobs(fit)), numeric(1))
  expect_reference(data.frame(case = known_cases, n = unname(ours)),
                   data.frame(case = known_cases,
                              n = vapply(known_cases, \(case) methods_fit(case)$n_observations,
                                         numeric(1))),
                   reference = mplus_methods,
                   covers = c("lpa()", "lca()", "nobs.multilpa_known_class()"),
                   quantity = "number of observations", tolerance = 0, key = "case")
})

test_that("summary() carries Mplus's fit statistics", {
  covers <- c("lpa()", "lca()", "summary.multilpa_known_class()")
  invisible(lapply(known_cases, \(case) {
    summarised <- summary(known_fits[[case]])
    expect_s3_class(summarised, "summary_multilpa_known_class")
    criteria <- as.data.frame(summarised$tables$information_criteria)
    printed <- methods_fit(case)
    expect_reference(criteria$log_likelihood, printed$log_likelihood, reference = mplus_methods,
                     covers = covers, tolerance = half_place(3L) + 1e-5,
                     quantity = sprintf("log likelihood in summary(), %s", case))
    expect_reference(c(criteria$aic, criteria$bic), c(printed$aic, printed$bic),
                     reference = mplus_methods, covers = covers, tolerance = half_place(3L) + 2e-5,
                     key = c("AIC", "BIC"), quantity = sprintf("AIC and BIC in summary(), %s", case))
    expect_reference(c(criteria$n_parameters, criteria$n_observations),
                     c(printed$n_parameters, printed$n_observations), reference = mplus_methods,
                     covers = covers, tolerance = 0, key = c("parameters", "observations"),
                     quantity = sprintf("free parameters and observations in summary(), %s", case))
  }))
})

test_that("the tables of summary() carry Mplus's estimates of every latent class pattern", {
  covers <- c("lpa()", "lca()", "summary.multilpa_known_class()")
  tolerance <- half_place(3L) + 1e-5
  invisible(lapply(continuous_cases, \(case) {
    profiles <- as.data.frame(summary_tables[[case]]$profiles)
    invisible(lapply(c(Means = "mean", Variances = "variance"), \(column) {
      block <- names(which(c(Means = "mean", Variances = "variance") == column))
      printed <- mplus_block(case, block)
      expect_reference(table_values(case, profiles, column, printed, tolower(printed$parameter)),
                       printed$estimate, reference = mplus_methods, covers = covers,
                       tolerance = tolerance,
                       key = paste(printed$cg, printed$c, printed$parameter),
                       quantity = sprintf("%s of the patterns in summary()'s profiles, %s",
                                          tolower(block), case))
    }))
  }))
  printed <- mplus_block("lca2_measurement", "Thresholds")
  responses <- as.data.frame(summary_tables$lca2_measurement$responses)
  item <- tolower(sub("\\$.*$", "", printed$parameter))
  cut <- sub("^.*\\$", "", printed$parameter)
  ours <- table_values("lca2_measurement", responses, "threshold", printed, item,
                       extra = list(column = "category", value = cut))
  expect_reference(ours, printed$estimate, reference = mplus_methods, covers = covers,
                   tolerance = tolerance, key = paste(printed$cg, printed$c, printed$parameter),
                   quantity = "thresholds of the patterns in summary()'s responses, lca2_measurement")
  # A pattern's proportion: the known class's share times the profile's
  # share within it. Five printed decimals.
  invisible(lapply(known_cases, \(case) {
    shares <- as.data.frame(summary_tables[[case]]$profile_probabilities)
    patterns <- mplus_methods$patterns[mplus_methods$patterns$case == case, ]
    at <- match(paste(known_levels(case)[patterns$cg], class_order[patterns$c, case]),
                paste(shares$known_class, shares$profile))
    expect_reference(shares$probability[at] * shares$known_class_probability[at],
                     patterns$proportion, reference = mplus_methods, covers = covers,
                     tolerance = half_place(5L) + 1e-6, key = paste(patterns$cg, patterns$c),
                     quantity = sprintf("proportions of the patterns in summary()'s profile_probabilities, %s", case))
  }))
})

# Mplus saves the probabilities with ten decimals; the two programs stop
# their iterations at different points. Shown: 1.8e-8 (ex721), 8.2e-7
# (lpa2m_means) and 8.8e-7 (lca2_measurement).
known_posterior_tolerance <- 2e-6
# Mplus's saved probabilities of a case as records by latents' profiles: the
# record's own known class's two patterns (the others are zero).
saved_posteriors <- function(case) {
  saved <- mplus_methods$saved[[case]]
  cprob <- matrix(unlist(saved$cprob), ncol = 4L)
  cg <- match(known_data[[case]]$g, known_levels(case))
  stopifnot("Mplus's known class is the grouping column's level" = identical(cg, as.integer(saved$cg)))
  # CPROB1-CPROB4 are the patterns (1 1), (1 2), (2 1), (2 2).
  own <- cbind(cprob[cbind(seq_along(cg), 2L * (cg - 1L) + 1L)],
               cprob[cbind(seq_along(cg), 2L * (cg - 1L) + 2L)])
  list(posterior = own[, order(class_order[, case]), drop = FALSE],
       class = class_order[as.integer(saved$c), case], outside = 1 - rowSums(own))
}

test_that("predict() gives Mplus's saved posterior probabilities and most likely classes", {
  covers <- c("lpa()", "lca()", "predict.multilpa_known_class()")
  invisible(lapply(known_cases, \(case) {
    fit <- known_fits[[case]]
    saved <- saved_posteriors(case)
    expect_lt(max(abs(saved$outside)), 1e-9)
    posterior <- stats::predict(fit, type = "posterior")
    expect_identical(posterior$row, seq_len(nrow(known_data[[case]])))
    ours <- cbind(posterior$probability_profile_1, posterior$probability_profile_2)
    expect_reference(ours, saved$posterior, reference = mplus_methods, covers = covers,
                     tolerance = known_posterior_tolerance,
                     quantity = sprintf("posterior probabilities of the profiles, every record, %s", case))
    # The most likely class, on the records where it is not a near tie in
    # either program (a posterior within 1e-4 of one half).
    clear <- abs(saved$posterior[, 1L] - 0.5) > 1e-4
    modal <- stats::predict(fit, type = "class")
    expect_reference(modal$profile[clear], saved$class[clear], reference = mplus_methods,
                     covers = covers, tolerance = 0,
                     quantity = sprintf("most likely profile, %d of %d records, %s", sum(clear),
                                        length(clear), case))
    # New data: the first 60 records scored as new rows.
    rows <- seq_len(60L)
    scored <- stats::predict(fit, newdata = known_data[[case]][rows, ], type = "posterior")
    expect_reference(cbind(scored$probability_profile_1, scored$probability_profile_2),
                     saved$posterior[rows, ], reference = mplus_methods, covers = covers,
                     tolerance = known_posterior_tolerance,
                     quantity = sprintf("posterior probabilities of 60 records given as newdata, %s", case))
  }))
})


# The joint log density of every record with each profile, from the rows of
# summary()'s tables: log P(k | h) + sum_j log f(y_j | k, h) over the
# record's observed indicators (normal with the tabled mean and variance, or
# the tabled probability of the observed category).
independent_joint <- function(case) {
  data <- known_data[[case]]
  vars <- known_vars[[case]]
  shares <- as.data.frame(summary_tables[[case]]$profile_probabilities)
  continuous <- case %in% continuous_cases
  table <- as.data.frame(if (continuous) summary_tables[[case]]$profiles else
    summary_tables[[case]]$responses)
  vapply(1:2, \(profile) {
    terms <- vapply(vars, \(variable) {
      value <- if (continuous) {
        at <- match(paste(data$g, profile, variable),
                    paste(table$known_class, table$profile, table$indicator))
        stats::dnorm(data[[variable]], table$mean[at], sqrt(table$variance[at]), log = TRUE)
      } else {
        at <- match(paste(data$g, profile, variable, data[[variable]]),
                    paste(table$known_class, table$profile, table$indicator, table$category))
        log(table$probability[at])
      }
      ifelse(is.na(data[[variable]]), 0, value)
    }, numeric(nrow(data)))
    log(shares$probability[match(paste(data$g, profile),
                                 paste(shares$known_class, shares$profile))]) + rowSums(terms)
  }, numeric(nrow(data)))
}
known_definition <- "independent: Bayes' rule on the mixture written from the model's definition at the tabled estimates, base R"

test_that("predict() gives the posterior probabilities and classes of Bayes' rule", {
  covers <- c("lpa()", "lca()", "predict.multilpa_known_class()")
  invisible(lapply(known_cases, \(case) {
    fit <- known_fits[[case]]
    joint <- independent_joint(case)
    top <- apply(joint, 1L, max)
    reference <- exp(joint - (top + log(rowSums(exp(joint - top)))))
    posterior <- stats::predict(fit, type = "posterior")
    expect_identical(posterior$row, seq_len(nrow(known_data[[case]])))
    expect_reference(cbind(posterior$probability_profile_1, posterior$probability_profile_2),
                     reference, reference = known_definition, covers = covers, tolerance = 1e-9,
                     quantity = sprintf("posterior probabilities of the profiles, every record, %s", case))
    clear <- abs(reference[, 1L] - 0.5) > 1e-6
    modal <- stats::predict(fit, type = "class")
    expect_reference(modal$profile[clear], max.col(reference)[clear], reference = known_definition,
                     covers = covers, tolerance = 0,
                     quantity = sprintf("most likely profile, %d of %d records, %s", sum(clear),
                                        length(clear), case))
    expect_reference(modal$posterior[clear], apply(reference, 1L, max)[clear],
                     reference = known_definition, covers = covers, tolerance = 1e-9,
                     quantity = sprintf("posterior probability of the most likely profile, %s", case))
    # New data: the first 60 records scored as new rows.
    rows <- seq_len(60L)
    scored <- stats::predict(fit, newdata = known_data[[case]][rows, ], type = "posterior")
    expect_reference(cbind(scored$probability_profile_1, scored$probability_profile_2),
                     reference[rows, ], reference = known_definition, covers = covers,
                     tolerance = 1e-9,
                     quantity = sprintf("posterior probabilities of 60 records given as newdata, %s", case))
  }))
})

test_that("predict(type = \"density\") is the mixture density of the summary's tables", {
  covers <- c("lpa()", "lca()", "predict.multilpa_known_class()")
  invisible(lapply(known_cases, \(case) {
    joint <- independent_joint(case)
    top <- apply(joint, 1L, max)
    density <- stats::predict(known_fits[[case]], type = "density")
    expect_reference(density$log_density, top + log(rowSums(exp(joint - top))),
                     reference = known_definition, covers = covers, tolerance = 1e-9,
                     quantity = sprintf("log density of every record, %s", case))
  }))
})
