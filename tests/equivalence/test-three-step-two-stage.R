# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The two-stage joint estimator of a time to an event,
# three_step(event = , method = "two_stage") (STEP-10), against
#
#   lcmm::externVar(method = "twoStageJoint", varest = "none")
#
# on the same data: 300 persons, a latent class growth model of five visits
# (lcmm::hlme without random effects, one residual standard error; latents'
# mixture_regression(class_level = "group", variance = "equal")), and a
# Weibull hazard of its own in each class (hazardtype = "Specific",
# logscale = TRUE: log(Weibull1) = -location / scale, log(Weibull2) =
# -log(scale)). hlme is started from a one-class fit and reaches the same
# maximum as latents (checked on the posteriors below). lcmm's default
# variance (varest = "Hessian") adds the stage-one uncertainty, which
# latents does not: the standard errors are compared with varest = "none".
# Design and tolerances: equivalence/survival-leftovers/README.md.

two_stage_long <- withr::with_seed(41, {
  n <- 300
  truth <- 1L + stats::rbinom(n, 1L, 0.55)
  time <- stats::rweibull(n, shape = c(2, 1.3)[truth], scale = exp(c(2, 0.8)[truth]))
  censoring <- stats::runif(n, 2, 12)
  person <- data.frame(id = seq_len(n), years = pmin(time, censoring),
                       died = as.numeric(time <= censoring), truth = truth)
  long <- merge(person, data.frame(visit = 0:4))
  long <- long[order(long$id, long$visit), ]
  long$y <- c(0, 0.5)[long$truth] + c(0.2, 0.45)[long$truth] * long$visit +
    stats::rnorm(nrow(long), 0, 1)
  rownames(long) <- NULL
  long
})

test_that("two_stage is lcmm's twoStageJoint with a Weibull hazard in each class", {
  skip_without_reference(c("lcmm", "survival"))
  data <- two_stage_long
  ours_fit <- mixture_regression(y ~ visit, data, n_classes = 2, id = "id",
                                 class_level = "group", variance = "equal", n_starts = 4,
                                 seed = 1)
  # externVar() reads the function's name and the random part back from the
  # fit's call: `lcmm::hlme` is three names there, and a random part left at its
  # default is absent, each an error.
  hlme <- lcmm::hlme
  one <- hlme(y ~ visit, random = ~ -1, subject = "id", ng = 1, data = data, verbose = FALSE)
  primary <- hlme(y ~ visit, mixture = ~visit, random = ~ -1, subject = "id", ng = 2,
                  data = data, B = one, verbose = FALSE, convB = 1e-9, convL = 1e-9, convG = 1e-9)
  expect_equal(primary$conv, 1)
  # latents' class of each of hlme's classes, by the posteriors.
  ours_posteriors <- latents:::.trajectory_three_step_inputs(ours_fit, data, "years")$pieces$posteriors
  theirs_posteriors <- as.matrix(primary$pprob[c("prob1", "prob2")])
  classes <- if (stats::cor(ours_posteriors[, 1L], theirs_posteriors[, 1L]) > 0) 1:2 else 2:1
  cells <- list(sprintf("person %d", seq_len(nrow(theirs_posteriors))), c("class_1", "class_2"))
  # 1e-4 absolute, the tolerance of the design: the maxima of two programs' optimisers.
  expect_reference(matrix(ours_posteriors[, classes], ncol = 2L, dimnames = cells),
                   matrix(theirs_posteriors, ncol = 2L, dimnames = cells), reference = "lcmm",
                   covers = "mixture_regression()", quantity = "stage-one posterior class probabilities",
                   tolerance = 1e-4, measure = "absolute",
                   note = "Package side: the posteriors three_step() reads from the mixture_regression() fit (.trajectory_three_step_inputs); reference: lcmm::hlme()'s pprob.")
  joint <- lcmm::externVar(primary, survival = survival::Surv(years, died) ~ 1,
                           hazard = "Weibull", hazardtype = "Specific", logscale = TRUE,
                           subject = "id", data = data, method = "twoStageJoint",
                           varest = "none", verbose = FALSE)
  expect_equal(joint$conv, 1)
  table <- as.data.frame(three_step(ours_fit, data, "years", event = "died",
                                    method = "two_stage", vcov_type = "observed"))
  location <- subset(table, parameter == "location")$estimate[classes]
  scale <- subset(table, parameter == "scale")$estimate[classes]
  weibull <- joint$best[grepl("Weibull", names(joint$best))]
  first <- weibull[grepl("Weibull1", names(weibull))]
  second <- weibull[grepl("Weibull2", names(weibull))]
  expect_length(first, 2L)
  # 1e-3 absolute, the tolerance of the design, in lcmm's metric (logscale = TRUE).
  expect_reference(-location / scale, unname(first), reference = "lcmm", covers = "three_step()",
                   quantity = "log(Weibull1) = -location / scale, two-stage joint estimator",
                   tolerance = 1e-3, measure = "absolute", key = c("class_1", "class_2"))
  expect_reference(-log(scale), unname(second), reference = "lcmm", covers = "three_step()",
                   quantity = "log(Weibull2) = -log(scale), two-stage joint estimator",
                   tolerance = 1e-3, measure = "absolute", key = c("class_1", "class_2"))
})
