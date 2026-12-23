# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(random_intercept = TRUE) with a second-order chain or a stayer class
# beside the other options, against Mplus 9.1.1: a second-order chain with
# transitions per occasion, with a covariate of the initial logit, with a
# covariate of the moves, with measurement per occasion (of every item, and
# of the first only) and with a direct effect; a stayer class with a
# covariate of the initial logits, with a covariate of its share, with
# measurement per occasion (of every item, and of the first only), with a
# direct effect, and beside two group classes of movers with their covariate; a
# stayer class beside movers of second order. TYPE = MIXTURE, ESTIMATOR =
# ML, ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(50). The other
# pair (a second-order chain with group classes) has no finished Mplus run:
# lta() refuses it.
# The runs are in the kit equivalence/ri-lta-cross/ (2026-12-22); every
# compared quantity is a NEW parameter of the run's MODEL CONSTRAINT, so
# that the fixture holds Mplus's own standard error of it
# (fixtures/make-lta-random-intercept-cross.py).
#
# Tolerances, fixed before the comparisons were run, are those of
# test-lta-random-intercept-chain.R and -options.R, which have the same
# Mplus settings: 1e-3 on the log likelihood, 1e-4 on estimates, 1e-4
# relative on standard errors (both programs from the observed information).
# Each model's log likelihood is also compared with the definition's
# (helper-lta-random-intercept-general.R: base R, a sum over the classes of
# persons and every path of states on 201 Gauss-Hermite nodes), to 1e-6.
#
# Mplus's classes are matched to the profiles, and its classes of movers to
# the group classes, by the labelling under which the thresholds and the
# chains are nearest (helper-lta-random-intercept-cross.R, which also holds
# how each of Mplus's quantities is read from latents' coefficients).

cross_read <- function(name) {
  utils::read.csv(reference_data(sprintf("data/lta-random-intercept-cross-%s.csv", name)))
}
cross_fixture <- function(case) {
  reference_fixture(sprintf("fixtures/lta-random-intercept-cross-%s-mplus.json", case))
}
cross_items <- c("u1", "u2", "u3")
cross_fit <- function(data, ...) {
  lta(data, cross_items, id = "id", time = "time", n_profiles = 2, categorical = cross_items,
      random_intercept = TRUE, n_starts = 2, seed = 1, ...)
}

# Why Mplus's standard errors of some quantities are outside the tolerance.
# Established on the second-order model of test-lta-random-intercept-chain.R
# (kit equivalence/ri-lta-chain/, sec_se_*.inp, sec-se.R and sec-se-rule.R,
# 2026-12-22).
cross_error_reason <- paste(
  "Mplus's standard errors from its observed information (ESTIMATOR = ML) are below",
  "latents' by up to 3e-4 of their value, the loadings' most, at estimates and a log",
  "likelihood that agree. The difference is in Mplus's second derivatives: on the",
  "second-order model of the chain kit its standard errors from first derivatives only",
  "(ESTIMATOR = MLF) are within 9.3e-6 of latents' of the same kind (the outer product",
  "of the scores), while those from the observed information are 0.7e-4 to 2.7e-4",
  "lower and those of the sandwich (MLR) 4.6e-4 to 8.1e-4 lower; tighter convergence",
  "(MCONVERGENCE = 1e-11) leaves them unchanged and ADAPTIVE = OFF moves them to",
  "0.5e-4 to 2.1e-4 lower. latents' are those of the likelihood itself: second",
  "differences of the definition's log likelihood on plain Gauss-Hermite rules of 50 and",
  "69 nodes give them to 1.2e-5 (equivalence/ri-lta-chain/sec-se.R, sec-se-rule.R).")

# One model against its Mplus run and against the definition. `definition`
# holds the definition's arguments that state the model's options; `known`
# names the kinds of quantity whose standard errors are known to be outside
# the tolerance (`cross_error_reason`).
expect_cross_case <- function(fit, mplus, data, data_name, definition = list(),
                              known = character()) {
  estimate <- unlist(mplus$estimate)
  error <- unlist(mplus$standard_error)
  keys <- names(estimate)
  expect_reference(as.numeric(logLik(fit)), mplus$log_likelihood, reference = "Mplus",
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood,", data_name), tolerance = 1e-3)
  expect_reference(length(coef(fit)), mplus$n_parameters, reference = "Mplus",
                   covers = c("lta()", "coef.multilpa_ri_lta()"),
                   quantity = paste("number of free parameters,", data_name), tolerance = 0)
  labels <- cross_labels(fit, estimate)
  ours <- cross_quantities(fit, keys, labels$classes, labels$groups)
  # Mplus's sign of the loadings is arbitrary; latents' sum is positive.
  loadings <- grepl("^loading", keys)
  estimate[loadings] <- sign(sum(estimate[loadings])) * estimate[loadings]
  blocks <- list(
    "loadings of the random intercept" = loadings,
    "thresholds of the items and direct effects" = grepl("^(threshold|direct)", keys),
    "initial logits and their slopes" = grepl("^initial", keys),
    "logits of the first-order moves and their slopes" = grepl("^move\\.", keys),
    "logits of the second-order moves and their slopes" = grepl("^move2(gap)?\\.", keys),
    "logits of the classes of persons and their slopes" = grepl("^class", keys))
  stopifnot("every quantity of the fixture must be compared" =
              all(Reduce(`+`, blocks) == 1L),
            "`known` must name kinds of quantity" = all(known %in% names(blocks)))
  invisible(lapply(names(blocks)[vapply(blocks, any, logical(1))], function(block) {
    held <- blocks[[block]]
    expect_reference(unname(ours$estimate[held]), unname(estimate[held]), reference = "Mplus",
                     covers = c("lta()", "coef.multilpa_ri_lta()"),
                     quantity = paste0(block, ", ", data_name), tolerance = 1e-4)
    quantity <- paste0("standard errors of the ", block, ", ", data_name)
    if (block %in% known) {
      return(expect_known_difference(
        unname(ours$error[held]), unname(error[held]), reference = "Mplus",
        covers = c("lta()", "vcov.multilpa_ri_lta()"), quantity = quantity,
        tolerance = 1e-4, measure = "relative", reason = cross_error_reason))
    }
    expect_reference(unname(ours$error[held]), unname(error[held]), reference = "Mplus",
                     covers = c("lta()", "vcov.multilpa_ri_lta()"), quantity = quantity,
                     tolerance = 1e-4, measure = "relative")
  }))
  by_definition <- do.call(ri_general_loglik, c(list(coef(fit), data, cross_items, 2L),
                                                definition))
  expect_reference(as.numeric(logLik(fit)), by_definition,
                   reference = paste("independent: sum over the classes of persons and the",
                                     "paths of states on 201 Gauss-Hermite nodes, base R"),
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood at the estimates,", data_name),
                   tolerance = 1e-6)
}

test_that("a second-order random-intercept model with transitions per occasion equals Mplus's", {
  data <- cross_read("so")
  fit <- cross_fit(data, order = 2, transitions = "occasion")
  expect_cross_case(fit, cross_fixture("so-occasion"), data,
                    "second-order panel, later moves per occasion",
                    list(transitions = "occasion", order = 2L))
  # The table of the later moves holds the probabilities of the logits.
  table <- as.data.frame(get_results(fit, "second_order_transitions"))
  leaving <- table[table$from != table$to, ]
  name <- sprintf("transition2.occasion_%d.profile_%d.profile_%d->profile_%d",
                  leaving$occasion, leaving$previous, leaving$from, leaving$to)
  expect_reference(leaving$probability, unname(stats::plogis(coef(fit)[name])),
                   reference = paste("independent: the inverse logit of the coefficient",
                                     "that the row's occasion and profiles name"),
                   covers = "get_results.multilpa_ri_lta()",
                   quantity = "second-order transition probabilities per occasion",
                   tolerance = 1e-10)
})

test_that("a second-order random-intercept model with an initial covariate equals Mplus's", {
  data <- cross_read("so")
  fit <- cross_fit(data, order = 2, initial_covariates = "x")
  expect_cross_case(fit, cross_fixture("so-initial"), data,
                    "second-order panel, covariate of the initial logit",
                    list(initial_covariates = "x", order = 2L),
                    known = "loadings of the random intercept")
})

test_that("a second-order random-intercept model with a transition covariate equals Mplus's", {
  data <- cross_read("so")
  fit <- cross_fit(data, order = 2, transition_covariates = "z")
  expect_cross_case(fit, cross_fixture("so-transition"), data,
                    "second-order panel, covariate of the moves",
                    list(transition_covariates = "z", order = 2L),
                    known = "loadings of the random intercept")
})

test_that("a second-order random-intercept model with measurement per occasion equals Mplus's", {
  data <- cross_read("so")
  fit <- cross_fit(data, order = 2, measurement = "occasion")
  expect_cross_case(fit, cross_fixture("so-measurement"), data,
                    "second-order panel, measurement per occasion",
                    list(occasion_items = cross_items, order = 2L))
})

test_that("a second-order random-intercept model with one item per occasion equals Mplus's", {
  data <- cross_read("so")
  fit <- cross_fit(data, order = 2, measurement = list(occasion = "u1"))
  expect_cross_case(fit, cross_fixture("so-partial"), data,
                    "second-order panel, the first item measured per occasion",
                    list(occasion_items = "u1", order = 2L))
})

cross_direct <- data.frame(indicator = "u1", covariate = "z", varying = FALSE)

test_that("a second-order random-intercept model with a direct effect equals Mplus's", {
  data <- cross_read("so")
  fit <- cross_fit(data, order = 2, direct_effects = "u1 ~ z")
  expect_cross_case(fit, cross_fixture("so-direct"), data,
                    "second-order panel, direct effect",
                    list(direct = cross_direct, order = 2L),
                    known = "loadings of the random intercept")
})

test_that("a random-intercept model with stayers and an initial covariate equals Mplus's", {
  data <- cross_read("st")
  fit <- cross_fit(data, mover_stayer = TRUE, initial_covariates = "x")
  expect_cross_case(fit, cross_fixture("st-initial"), data,
                    "panel with stayers, covariate of the initial logits",
                    list(initial_covariates = "x", mover_stayer = TRUE),
                    known = c("loadings of the random intercept",
                              "logits of the classes of persons and their slopes"))
})

test_that("a random-intercept model with a covariate of the stayers' share equals Mplus's", {
  data <- cross_read("st")
  fit <- cross_fit(data, mover_stayer = TRUE, group_covariates = "w")
  expect_cross_case(fit, cross_fixture("st-covariate"), data,
                    "panel with stayers, covariate of their share",
                    list(group_covariates = "w", mover_stayer = TRUE),
                    known = "loadings of the random intercept")
})

# Mplus reached this maximum from one of its twelve final starts (the others
# end at -18425.080 and below); latents reaches the same one.
test_that("a random-intercept model with stayers and measurement per occasion equals Mplus's", {
  data <- cross_read("st")
  fit <- cross_fit(data, mover_stayer = TRUE, measurement = "occasion")
  expect_cross_case(fit, cross_fixture("st-measurement"), data,
                    "panel with stayers, measurement per occasion",
                    list(occasion_items = cross_items, mover_stayer = TRUE),
                    known = "loadings of the random intercept")
})

test_that("a random-intercept model with stayers and a direct effect equals Mplus's", {
  data <- cross_read("st")
  fit <- cross_fit(data, mover_stayer = TRUE, direct_effects = "u1 ~ z")
  expect_cross_case(fit, cross_fixture("st-direct"), data,
                    "panel with stayers, direct effect",
                    list(direct = cross_direct, mover_stayer = TRUE),
                    known = c("loadings of the random intercept",
                              "logits of the classes of persons and their slopes"))
})

test_that("a random-intercept model with stayers and two classes of movers equals Mplus's", {
  data <- cross_read("sh")
  fit <- cross_fit(data, mover_stayer = TRUE, n_group_classes = 2, group_covariates = "w")
  mplus <- cross_fixture("sh-group")
  expect_cross_case(fit, mplus, data, "panel with stayers and two classes of movers",
                    list(group_covariates = "w", n_group_classes = 2L, mover_stayer = TRUE),
                    known = c("loadings of the random intercept",
                              "logits of the first-order moves and their slopes",
                              "logits of the classes of persons and their slopes"))
})

# Mplus reached this maximum from one of its twelve final starts (the others
# end at -27618.316 and -27623.229); latents reaches the same one. In the
# Mplus input the stayers' logit of class 1 at the later occasions is -20
# plus 40 from class 1 two occasions back plus the movers' slope on the
# class one back (equivalence/ri-lta-cross/make-inputs.py, `dotted`).
test_that("a random-intercept model with stayers and second-order movers equals Mplus's", {
  data <- cross_read("sp")
  fit <- cross_fit(data, order = 2, mover_stayer = TRUE)
  expect_cross_case(fit, cross_fixture("sp-second"), data,
                    "panel with stayers and second-order movers",
                    list(mover_stayer = TRUE, order = 2L),
                    known = c("loadings of the random intercept",
                              "logits of the classes of persons and their slopes"))
})

test_that("a random-intercept model with stayers and one item per occasion equals Mplus's", {
  data <- cross_read("st")
  fit <- cross_fit(data, mover_stayer = TRUE, measurement = list(occasion = "u1"))
  expect_cross_case(fit, cross_fixture("st-partial"), data,
                    "panel with stayers, the first item measured per occasion",
                    list(occasion_items = "u1", mover_stayer = TRUE),
                    known = "loadings of the random intercept")
})
