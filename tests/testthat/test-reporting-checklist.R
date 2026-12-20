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

# One cell of a guideline table: the column `column` of the row of item `id`.
answer <- function(table, id, column = "value") {
  cell <- table[[column]][table$item == id]
  stopifnot("one row per item" = length(cell) == 1L)
  cell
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

test_that("a guideline that does not cover the object is refused by class", {
  expect_error(get_checks(checklist_lpa, guideline = "grolts"),
               class = "latents_unsupported_guideline")
  expect_error(get_checks(checklist_lca, guideline = "grolts"),
               class = "latents_bad_argument")
  expect_error(get_checks(faithful, guideline = "grolts"), class = "latents_not_a_fit")
  expect_error(get_checks(diagnostics(checklist_growth, plots = FALSE), guideline = "grolts"),
               class = "latents_not_a_fit")
  expect_error(get_checks(checklist_growth, guideline = "strobe"),
               class = "latents_bad_argument")
  expect_error(get_checks(checklist_growth, guideline = c("grolts", "weller")),
               class = "latents_bad_argument")
})

# --- Weller, Bowen & Faubert (2020), Table 1 ----------------------------------

# The nine entries of Table 1, "Information to Include in an LCA Report"
# (Journal of Black Psychology 46(4), p. 296), copied from the article.
weller_table_1 <- c(
  "Rationale for the selected indicator variables, if based on theory",
  "Rationale for conducting exploratory models, if not based on theory",
  "Data characteristics (e.g., descriptive statistics, missing data)",
  "Statistical package and year",
  "Estimation method",
  paste("Criteria used for selecting class model, both statistical (e.g., BIC, SABIC, CAIC)",
        "and substantive"),
  paste("Table that includes at least two fit criteria, entropy, and smallest average latent",
        "class posterior probability"),
  "Figure of identified classes",
  "Number of sample or percentage of sample in each class")

test_that("the list of Weller et al. has the nine entries of its Table 1, in order", {
  table <- get_checks(checklist_lca, guideline = "weller")
  expect_s3_class(table, "data.frame")
  expect_named(table, c("item", "guideline", "answered", "value", "source"))
  expect_identical(table$item, as.character(1:9))
  expect_identical(table$guideline, weller_table_1)
  expect_true(all(table$answered %in% c("yes", "no", "not determinable")))
  expect_false(anyNA(table))
  expect_true(all(nzchar(table$value)))
})

test_that("each value of the Weller list is the one its accessor returns", {
  table <- get_checks(checklist_lca, guideline = "weller")
  fit <- get_results(checklist_lca, "information_criteria")
  replication <- get_replication(checklist_lca)
  expect_match(answer(table, "1"), paste(checklist_items, collapse = ", "), fixed = TRUE)
  expect_match(answer(table, "4"), as.character(utils::packageVersion("latents")),
               fixed = TRUE)
  expect_identical(answer(table, "5", "answered"), "yes")
  expect_match(answer(table, "5"), sprintf(
    "best log likelihood reached by: %d of %d starts", replication$n_best_replicated,
    replication$n_starts), fixed = TRUE)
  expect_match(answer(table, "6"), sprintf("%.2f", fit$bic_individual), fixed = TRUE)
  expect_identical(answer(table, "7", "answered"), "yes")
  expect_match(answer(table, "7"), sprintf(
    "AIC %.2f, BIC %.2f, SABIC %.2f, CAIC %.2f", fit$aic, fit$bic_individual,
    fit$sabic_individual, fit$caic_individual), fixed = TRUE)
  entropy <- subset(get_entropy(checklist_lca), level == "individuals")$relative_entropy
  expect_match(answer(table, "7"), sprintf("relative entropy: %.3f", entropy), fixed = TRUE)
  expect_match(answer(table, "7"), sprintf(
    "lowest average posterior: %.3f", min(get_classification(checklist_lca)$average_posterior)),
    fixed = TRUE)
  sizes <- get_classification(checklist_lca)
  expect_identical(answer(table, "9"), paste(sprintf(
    "class %s: %s assigned (%.1f%%), estimated share %.1f%%", sizes$class,
    format(sizes$n_modal, trim = TRUE), 100 * sizes$proportion_modal,
    100 * sizes$estimated_proportion), collapse = "; "))
  expect_identical(answer(table, "8", "source"), "plot_all(fit)")
})

test_that("the Weller list marks what the author supplies and does not depend on the fit", {
  classes <- get_checks(checklist_lca, guideline = "weller")
  profiles <- get_checks(checklist_lpa, guideline = "weller")
  author <- c("1", "2", "3", "6")
  expect_true(all(subset(classes, classes$item %in% author)$answered == "not determinable"))
  expect_true(all(startsWith(subset(classes, classes$item %in% author)$value,
                             "author to supply")))
  # Invariant: entries and wording do not depend on the fit.
  expect_identical(classes$item, profiles$item)
  expect_identical(classes$guideline, profiles$guideline)
  expect_identical(get_checks(checklist_lca, guideline = "weller"), classes)
  # One class has no entropy and no classification to tabulate.
  one <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 1, n_starts = 2, seed = 1)
  expect_identical(answer(get_checks(one, guideline = "weller"), "7", "answered"), "no")
  # A two-level fit answers the same nine entries, its sizes named by level.
  nested <- quietly(multilpa(data.frame(faithful, g = rep(1:16, each = 17)),
                             c("eruptions", "waiting"), id = "g", n_profiles = 2,
                             n_group_classes = 2, n_starts = 4, seed = 1))
  two_level <- get_checks(nested, guideline = "weller")
  expect_identical(two_level$guideline, classes$guideline)
  expect_match(answer(two_level, "9"), "groups class 1", fixed = TRUE)
})

test_that("the Weller list refuses a fit that is no latent class or profile model", {
  expect_error(get_checks(checklist_growth, guideline = "weller"),
               class = "latents_unsupported_guideline")
  expect_error(get_checks(checklist_lcga, guideline = "weller"),
               class = "latents_bad_argument")
  expect_error(get_checks(faithful, guideline = "weller"), class = "latents_not_a_fit")
  expect_error(get_checks(checklist_lca, guideline = "Weller et al."),
               class = "latents_bad_argument")
})
