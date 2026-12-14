# Reporting-guideline tables: get_checks(fit, guideline = ). There is no
# numerical oracle; what is tested is that the item lists have the published
# layout, that every value is the one the accessor named in `source` returns,
# that the default table is untouched, and that a fit a guideline does not
# cover is refused by class.

skip_on_cran()

checklist_lpa <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
                     n_starts = 4, seed = 1)
checklist_items <- c("a", "b", "c", "d")
checklist_binary <- local({
  set.seed(1)
  stats::setNames(data.frame(replicate(4, stats::rbinom(200, 1, 0.4))), checklist_items)
})
checklist_lca <- quietly(lca(checklist_binary, checklist_items, n_classes = 2,
                             n_starts = 4, seed = 1))
checklist_persons <- subset(growth_scores, student <= 120)
checklist_growth <- quietly(mixture_regression(
  score ~ wave, checklist_persons, n_classes = 2, id = "student",
  class_level = "group", random = "wave", random_covariance = "equal",
  n_starts = 4, seed = 1))
checklist_lcga <- quietly(mixture_regression(
  score ~ wave, checklist_persons, n_classes = 2, id = "student",
  class_level = "group", n_starts = 4, seed = 1))

answer <- function(table, item, column = "value") {
  subset(table, table$item == item)[[column]]
}

test_that("the default table of checks is unchanged by the new argument", {
  expect_identical(names(formals(get_checks)), c("x", "guideline"))
  expect_null(formals(get_checks)$guideline)
  default <- get_results(diagnostics(checklist_lpa, plots = FALSE), "checks")
  expect_identical(get_checks(checklist_lpa), default)
  expect_identical(get_checks(checklist_lpa, guideline = NULL), default)
  expect_identical(get_checks(checklist_growth),
                   get_results(diagnostics(checklist_growth, plots = FALSE), "checks"))
})

test_that("GRoLTS has its 16 published items in 21 rows, in order", {
  table <- get_checks(checklist_growth, guideline = "grolts")
  expect_s3_class(table, "data.frame")
  expect_named(table, c("item", "guideline", "answered", "value", "source"))
  expect_identical(table$item, c("1", "2", "3a", "3b", "3c", "4", "5", "6a", "6b", "7", "8",
                                 "9", "10", "11", "12", "13", "14a", "14b", "14c", "15", "16"))
  expect_identical(unique(sub("[a-c]$", "", table$item)), as.character(1:16))
  expect_true(all(table$answered %in% c("yes", "no", "not determinable")))
  expect_false(anyNA(table))
  expect_true(all(nzchar(table$guideline)) && all(nzchar(table$value)))
  # The wording of the checklist (van de Schoot et al., 2017, Table 1).
  expect_identical(answer(table, "1", "guideline"),
                   "Is the metric of time used in the statistical model reported?")
  expect_identical(answer(table, "13", "guideline"), paste(
    "If classification of cases in a trajectory is the goal, is entropy reported?"))
  expect_identical(answer(table, "16", "guideline"), paste(
    "Are the syntax files available (either in the appendix, supplementary",
    "materials, or from the authors)?"))
})

test_that("each GRoLTS value is the one its accessor returns", {
  table <- get_checks(checklist_growth, guideline = "grolts")
  replication <- get_replication(checklist_growth)
  expect_match(answer(table, "9"), sprintf(
    "best log likelihood reached by: %d of %d starts", replication$n_best_replicated,
    replication$n_starts), fixed = TRUE)
  expect_identical(answer(table, "9", "answered"), "yes")
  expect_identical(answer(table, "13"), sprintf(
    "relative entropy %.3f", get_entropy(checklist_growth)$relative_entropy))
  sizes <- get_classification(checklist_growth)
  expect_identical(answer(table, "12"), paste(sprintf(
    "class %s: %s assigned (%.1f%%), estimated share %.1f%%", sizes$class,
    format(sizes$n_modal, trim = TRUE), 100 * sizes$proportion_modal,
    100 * sizes$estimated_proportion), collapse = "; "))
  fit <- get_results(checklist_growth, "fit")
  expect_match(answer(table, "6b"), sprintf("random-effect covariance %s",
                                            fit$random_covariance), fixed = TRUE)
  expect_match(answer(table, "6a"), sprintf("random %s", fit$random), fixed = TRUE)
  expect_match(answer(table, "11"), sprintf("%d classes", fit$n_classes), fixed = TRUE)
  expect_match(answer(table, "5"), as.character(utils::packageVersion("latents")),
               fixed = TRUE)
  expect_match(answer(table, "3c"), format(fit$n_observations), fixed = TRUE)
  expect_identical(answer(table, "8", "answered"), "no")
})

test_that("items only the author can answer are marked, with the same wording for every fit", {
  growth <- get_checks(checklist_growth, guideline = "grolts")
  lcga <- get_checks(checklist_lcga, guideline = "grolts")
  author <- c("1", "2", "3a", "3b", "4", "10", "16")
  several <- c("6a", "6b", "7", "11", "14b")
  expect_true(all(subset(growth, growth$item %in% c(author, several))$answered ==
                    "not determinable"))
  expect_true(all(startsWith(subset(growth, growth$item %in% author)$value,
                             "author to supply")))
  expect_true(all(startsWith(subset(growth, growth$item %in% several)$value,
                             "needs every fitted model")))
  # Invariant: items and wording do not depend on the fit.
  expect_identical(growth$item, lcga$item)
  expect_identical(growth$guideline, lcga$guideline)
  expect_match(answer(lcga, "6a"), "latent class growth analysis", fixed = TRUE)
  expect_identical(answer(lcga, "14c", "answered"), "no")
  expect_identical(answer(growth, "14c", "source"), "plot_individuals(fit)")
  expect_identical(get_checks(checklist_growth, guideline = "grolts"), growth)
})

test_that("the list after Weller et al. is filled from an lpa() and an lca() fit", {
  profiles <- get_checks(checklist_lpa, guideline = "weller")
  classes <- get_checks(checklist_lca, guideline = "weller")
  expect_named(profiles, c("item", "guideline", "answered", "value", "source"))
  # The count of the list this package holds; see the kit README on its source.
  expect_identical(profiles$item, as.character(1:15))
  expect_identical(classes$item, profiles$item)
  expect_identical(classes$guideline, profiles$guideline)
  expect_false(anyNA(profiles))
  fit <- get_results(checklist_lpa, "fit")
  expect_identical(answer(profiles, "2"), sprintf("%s observations", nrow(faithful)))
  expect_match(answer(profiles, "2"), format(fit$n_observations), fixed = TRUE)
  expect_match(answer(profiles, "3"), "2 continuous (eruptions, waiting)", fixed = TRUE)
  expect_match(answer(classes, "3"), "4 categorical (a, b, c, d)", fixed = TRUE)
  replication <- get_replication(checklist_lpa)
  expect_match(answer(profiles, "5"), sprintf(
    "best log likelihood reached by: %d of %d starts", replication$n_best_replicated,
    replication$n_starts), fixed = TRUE)
  expect_match(answer(profiles, "7"), sprintf("%.2f", fit$log_likelihood), fixed = TRUE)
  sizes <- get_classification(checklist_lpa)
  expect_match(answer(profiles, "9"), sprintf(
    "relative entropy %.3f", get_entropy(checklist_lpa)$relative_entropy), fixed = TRUE)
  expect_match(answer(profiles, "9"), paste(sprintf(
    "class %s %.3f", sizes$class, sizes$average_posterior), collapse = ", "), fixed = TRUE)
  expect_identical(answer(profiles, "10"), paste(sprintf(
    "class %s: %s assigned (%.1f%%), estimated share %.1f%%", sizes$class,
    format(sizes$n_modal, trim = TRUE), 100 * sizes$proportion_modal,
    100 * sizes$estimated_proportion), collapse = "; "))
  structure <- fit$covariance_structure
  expect_identical(answer(profiles, "11"), sprintf(
    "%d estimates, one row per class and indicator%s", nrow(get_results(checklist_lpa)),
    if (is.na(structure)) "" else sprintf("; covariance structure %s", structure)))
  expect_identical(answer(profiles, "12", "source"), "plot_profiles(fit)")
  expect_identical(answer(classes, "12", "source"), "plot_responses(fit)")
  expect_identical(answer(profiles, "14", "answered"), "not determinable")
  expect_identical(answer(profiles, "15", "answered"), "no")
})

test_that("a guideline that does not cover the object is refused by class", {
  expect_error(get_checks(checklist_lpa, guideline = "grolts"),
               class = "latents_unsupported_guideline")
  expect_error(get_checks(checklist_growth, guideline = "weller"),
               class = "latents_unsupported_guideline")
  expect_error(get_checks(checklist_lpa, guideline = "grolts"),
               class = "latents_bad_argument")
  expect_error(get_checks(faithful, guideline = "weller"), class = "latents_not_a_fit")
  expect_error(get_checks(diagnostics(checklist_lpa, plots = FALSE), guideline = "weller"),
               class = "latents_not_a_fit")
  expect_error(get_checks(checklist_lpa, guideline = "strobe"),
               class = "latents_bad_argument")
  expect_error(get_checks(checklist_lpa, guideline = c("grolts", "weller")),
               class = "latents_bad_argument")
})
