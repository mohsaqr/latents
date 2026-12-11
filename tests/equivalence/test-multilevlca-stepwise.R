# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# multilevLCA (Lyrvall, Di Mari, Bakk, Oser and Kuha 2024) against latents'
# two-level latent class model and its stepwise estimators (ledger row ML-07).
# multiLCA() without covariates returns the one-step maximum likelihood fit
# (its stepwise estimates are only starting values; fixedpars = 0, 1 and 2
# return the same fit), so it checks multilca(); fit_staged(), which holds
# the step-one measurement fixed, has no counterpart there. With a
# covariate, multiLCA(fixedpars = 1) is the two-step estimator (Bakk and
# Kuha 2018), and r3step() the bias-adjusted three-step estimator: two
# consistent estimators of the same logit that differ in a finite sample,
# recorded as a known difference.

skip_if_not_installed("multilevLCA")

stepwise_data <- function() {
  set.seed(7)
  n_groups <- 60
  per <- 25
  n <- n_groups * per
  group_class <- rep(1L + as.integer(stats::runif(n_groups) < 0.4), each = per)
  z <- round(stats::rnorm(n), 4)
  truth <- 1L + as.integer(stats::runif(n) < stats::plogis(c(-1, 1)[group_class] + 0.8 * z))
  items <- as.data.frame(lapply(1:6, function(j) stats::rbinom(n, 1L, c(0.8, 0.2)[truth])))
  names(items) <- paste0("u", 1:6)
  data.frame(group = rep(seq_len(n_groups), each = per), items, z = z)
}
data <- stepwise_data()
vars <- paste0("u", 1:6)

test_that("the two-level latent class model matches multilevLCA's multiLCA()", {
  theirs <- multilevLCA::multiLCA(data, Y = vars, iT = 2, id_high = "group", iM = 2,
                                  verbose = FALSE)
  ours <- suppressMessages(multilca(data, vars, "group", n_profiles = 2, n_group_classes = 2,
                                    n_starts = 20, seed = 1, tol = 1e-12))
  expect_reference(as.numeric(stats::logLik(ours)), utils::tail(as.vector(theirs$LLKSeries), 1L),
                   reference = "multilevLCA", covers = "multilca()", key = "log_likelihood",
                   quantity = "two-level LCA log likelihood", tolerance = 1e-6,
                   measure = "absolute", note = "multiLCA(iT = 2, iM = 2), tol 1e-8 on its side.")
  # Group classes in multilevLCA's order (it reorders by size, largest first).
  group_order <- order(ours$group_probabilities, decreasing = TRUE)
  expect_reference(unname(ours$group_probabilities[group_order]), as.vector(theirs$vOmega),
                   reference = "multilevLCA", covers = "multilca()",
                   key = c("group_class_1", "group_class_2"),
                   quantity = "group-class proportions", tolerance = 1e-5, measure = "absolute",
                   note = "Both at their convergence tolerance.")
  expect_reference(as.vector(t(ours$profile_probabilities[group_order, , drop = FALSE])),
                   as.vector(theirs$mPi), reference = "multilevLCA", covers = "multilca()",
                   key = c("C1|G1", "C2|G1", "C1|G2", "C2|G2"),
                   quantity = "class proportions within group classes", tolerance = 1e-5,
                   measure = "absolute", note = "Both at their convergence tolerance.")
})

test_that("r3step()'s three-step logit and multilevLCA's two-step logit differ as estimators", {
  two <- multilevLCA::multiLCA(data, Y = vars, iT = 2, Z = "z", fixedpars = 1, verbose = FALSE)
  single <- suppressMessages(lca(data, vars, n_classes = 2, n_starts = 10, seed = 1, tol = 1e-12))
  ours <- as.data.frame(r3step(single, data, "z", vcov_type = "observed"))
  # r3step reports class 1 against class 2; multilevLCA class 2 against class 1.
  expect_known_difference(-ours$estimate, as.vector(two$mGamma), reference = "multilevLCA",
                          covers = "r3step()", key = c("(Intercept)", "z"),
                          quantity = "membership logit on z, three-step against two-step",
                          tolerance = 1e-3, measure = "absolute",
                          reason = "multiLCA(fixedpars = 1) is the two-step estimator (measurement fixed, structural model by maximum likelihood); r3step() is the bias-adjusted three-step estimator. Both are consistent; on 1500 rows they differ by less than one standard error.")
})
