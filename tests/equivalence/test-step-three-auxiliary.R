# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The former Mplus AUXILIARY setting (DCAT), the Lanza-Tran-Bray class
# probabilities of a categorical distal outcome: three_step(method = "lanza")
# on a step-one fit whose membership covariates are the 0/1 columns of the
# outcome's categories (ledger row STEP-04).
#
# Mplus 9.1.1 refuses AUXILIARY = (DCAT), (DCON), (E) and (R) ("no longer
# available"), so the reference is rebuilt from two models it still fits
# (kit equivalence/step-three-auxiliary, fixtures/step-three-auxiliary.json,
# written by fixtures/make-step-three-auxiliary.py):
#   lanza    the same step-one model (c ON the category columns) with MODEL
#            CONSTRAINT applying Bayes' theorem with the sample shares of the
#            categories (Asparouhov and Muthen 2014, eq. 2);
#   onestep  the latent class model with the outcome as one more NOMINAL
#            indicator, whose class probabilities of the outcome are the same
#            (the joint model of class and outcome is saturated in both) and
#            whose delta-method errors, like DCAT's, carry the sampling of
#            the category shares (the constants of the first model do not).
# Mplus prints three decimals. Tolerances were fixed before the runs: 1e-3 on
# a probability and on a standard error (two units of the last printed
# digit: Mplus's rounding, its convergence, and for the errors the sample
# cross-products of shares and coefficients the delta method leaves out),
# 1e-3 on a log likelihood.
# Data (simulated by the kit's make-kit.py): a, 2 classes, 6 binary items, 3
# categories, n = 1000; b, 3 classes, 10 binary items, 6 categories, n = 2000
# (the design of Asparouhov and Muthen 2014, section 6.2); c, 2 classes, 5
# binary items, a binary outcome, n = 500.

reference <- reference_fixture("fixtures/step-three-auxiliary.json")
probabilities <- reference$probabilities
cases <- list(a = 2L, b = 3L, c = 2L)

fitted_case <- function(case) {
  data <- utils::read.csv(reference_data(sprintf("data/step-three-auxiliary-%s.csv", case)))
  items <- grep("^u", names(data), value = TRUE)
  columns <- grep("^d", names(data), value = TRUE)
  data$y <- factor(data$y)
  fit <- suppressMessages(lca(data, items, n_classes = cases[[case]], n_starts = 30, seed = 1,
                              tol = 1e-12, profile_covariates = columns))
  table <- as.data.frame(three_step(fit, data, "y", method = "lanza"))
  list(fit = fit, table = table)
}
# Mplus's classes in latents' numbering: the relabelling under which the
# probabilities are closest.
aligned <- function(table, expected, n_classes) {
  orders <- if (n_classes == 2L) list(1:2, 2:1) else
    list(1:3, c(1L, 3L, 2L), c(2L, 1L, 3L), c(2L, 3L, 1L), c(3L, 1L, 2L), 3:1)
  rows <- lapply(orders, function(order) {
    match(paste(order[table$class], table$category), paste(expected$class, expected$category))
  })
  distance <- vapply(rows, function(at) sum(abs(expected$estimate[at] - table$estimate)), numeric(1))
  expected[rows[[which.min(distance)]], , drop = FALSE]
}
fits <- lapply(stats::setNames(names(cases), names(cases)), fitted_case)

test_that("the step-one models with the categories as covariates match Mplus's", {
  for (case in names(cases)) {
    expected <- probabilities[probabilities$case == case & probabilities$model == "lanza", ]
    expect_reference(as.numeric(stats::logLik(fits[[case]]$fit)), expected$log_likelihood[[1L]],
                     reference = reference, covers = "lca()", key = "log_likelihood",
                     quantity = sprintf("case %s: step-one log likelihood (c ON the outcome's categories)", case),
                     tolerance = 1e-3, measure = "absolute",
                     note = "Mplus's H0 value, three decimals.")
  }
})

test_that("DCAT class probabilities match Bayes' theorem on Mplus's membership model", {
  for (case in names(cases)) {
    table <- fits[[case]]$table
    expected <- aligned(table, probabilities[probabilities$case == case &
                                               probabilities$model == "lanza", ], cases[[case]])
    expect_reference(table$estimate, expected$estimate, reference = reference,
                     covers = "three_step()", key = paste0("class_", table$class, "_category_", table$category),
                     quantity = sprintf("case %s: P(category | class), Lanza-Tran-Bray (DCAT)", case),
                     tolerance = 1e-3, measure = "absolute",
                     note = "Mplus MODEL CONSTRAINT: the sample share of the category times P(class | category), over its sum across categories.")
  }
})

test_that("DCAT class probabilities and their errors match Mplus's model with the outcome as a nominal indicator", {
  for (case in names(cases)) {
    table <- fits[[case]]$table
    expected <- aligned(table, probabilities[probabilities$case == case &
                                               probabilities$model == "onestep", ], cases[[case]])
    key <- paste0("class_", table$class, "_category_", table$category)
    expect_reference(table$estimate, expected$estimate, reference = reference,
                     covers = "three_step()", key = key,
                     quantity = sprintf("case %s: P(category | class) against the outcome as a nominal indicator", case),
                     tolerance = 1e-3, measure = "absolute",
                     note = "The joint model of class and outcome is saturated in both models, so the probabilities are the same.")
    expect_reference(table$standard_error, expected$standard_error, reference = reference,
                     covers = "three_step()", key = key,
                     quantity = sprintf("case %s: standard error of P(category | class)", case),
                     tolerance = 1e-3, measure = "absolute",
                     note = "Mplus MLR delta-method errors of the class probabilities of the nominal indicator; latents: delta method on Bayes' theorem with the sandwich covariance of the membership coefficients and the multinomial covariance of the category shares.")
  }
})
