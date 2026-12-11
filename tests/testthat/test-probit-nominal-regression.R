# mixture_regression(link = "probit") for binomial and ordinal outcomes, and
# mixture_regression(family = "nominal"). The references (glm, MASS::polr,
# nnet::multinom, flexmix, Mplus, Latent GOLD) are in
# tests/equivalence/test-probit-nominal-regression.R; these are the
# derivatives, the invariants, the methods and the refusals.

nominal_rows <- function(seed = 11, n = 600) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) < 0.4)
    eta_b <- ifelse(class == 1L, 2 + 1.5 * x, -1.5 - 1.5 * x) + 0.5 * z
    eta_c <- ifelse(class == 1L, 2.5 * x, 1 - 2 * x) - 0.4 * z
    probability <- cbind(1, exp(eta_b), exp(eta_c))
    probability <- probability / rowSums(probability)
    y <- vapply(seq_len(n), function(i) sample.int(3L, 1L, prob = probability[i, ]),
                integer(1))
    data.frame(x = x, z = z, y = factor(c("a", "b", "c")[y]))
  })
}

nominal_panel <- function(seed = 12, persons = 120) {
  withr::with_seed(seed, {
    class <- 1L + (stats::runif(persons) < 0.45)
    panel <- data.frame(id = rep(seq_len(persons), each = 4L), wave = rep(0:3, persons))
    k <- class[panel$id]
    eta_b <- ifelse(k == 1L, 1 - 0.6 * panel$wave, -1 + 0.8 * panel$wave)
    eta_c <- ifelse(k == 1L, -0.5 + 0.2 * panel$wave, 0.5 - 0.5 * panel$wave)
    probability <- cbind(1, exp(eta_b), exp(eta_c))
    probability <- probability / rowSums(probability)
    panel$y <- c("home", "school", "work")[vapply(seq_len(nrow(panel)), function(i) {
      sample.int(3L, 1L, prob = probability[i, ])
    }, integer(1))]
    panel
  })
}

probit_panel <- function(seed = 13, persons = 150) {
  withr::with_seed(seed, {
    class <- 1L + (stats::runif(persons) < 0.4)
    panel <- data.frame(id = rep(seq_len(persons), each = 5L), wave = rep(0:4, persons))
    eta <- ifelse(class[panel$id] == 1L, -0.8 + 0.1 * panel$wave, 0.6 + 0.4 * panel$wave)
    panel$u <- as.integer(stats::rnorm(nrow(panel)) < eta)
    panel
  })
}

ordinal_probit_rows <- function(seed = 14, n = 600) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) < 0.4)
    latent <- ifelse(class == 1L, 1.5 * x, 0.5 - 1.5 * x) + stats::rnorm(n)
    cuts <- rbind(c(-0.8, 0.6), c(-0.3, 1.2))
    y <- 1L + (latent > cuts[class, 1L]) + (latent > cuts[class, 2L])
    data.frame(x = x, y = factor(c("low", "mid", "high")[y],
                                 levels = c("low", "mid", "high"), ordered = TRUE))
  })
}

# A fit of a few EM steps, for derivatives away from the maximum: not
# converged, by design, which is what latents_unconverged says.
short_fit <- function(...) {
  expect_warning(fit <- mixture_regression(..., n_starts = 1, seed = 1, max_iter = 4,
                                           vcov_type = "none"),
                 class = "latents_unconverged")
  fit
}

# The analytic total score against numDeriv at a point off the maximum.
expect_scores_are_gradient <- function(fit, label) {
  estimate <- latents:::.mixture_pack(fit$spec, fit$params)
  theta <- estimate + withr::with_seed(1, stats::rnorm(length(estimate), sd = 0.1))
  params <- latents:::.mixture_unpack(fit$spec, theta, fit$params)
  log_likelihood <- function(t) {
    latents:::.mixture_expectation(fit$spec, latents:::.mixture_unpack(fit$spec, t, fit$params))$log_likelihood
  }
  analytic <- colSums(latents:::.mixture_unit_scores(fit$spec, params,
                                                     latents:::.mixture_expectation(fit$spec, params)))
  expect_equal(unname(analytic), numDeriv::grad(log_likelihood, theta), tolerance = 1e-6,
               info = label)
}

test_that("the binomial probit pieces are the derivatives of its log density", {
  y <- c(0, 1, 3, 5, 2)
  trials <- c(1, 1, 5, 5, 4)
  eta <- matrix(c(-1.2, 0.3, 2, -0.4, 0.8, 0.5, -2, 1.1, 3, -0.1), 5L, 2L)
  pieces <- latents:::.mixture_probit_pieces(y, trials, eta)
  at <- function(e) latents:::.mixture_probit_pieces(y, trials, e, derivatives = FALSE)$log_density
  expect_equal(at(eta), y * stats::pnorm(eta, log.p = TRUE) +
                 (trials - y) * stats::pnorm(-eta, log.p = TRUE), tolerance = 1e-14)
  h <- 1e-5
  expect_equal(pieces$gradient, (at(eta + h) - at(eta - h)) / (2 * h), tolerance = 1e-8)
  expect_equal(pieces$weight, -(at(eta + h) - 2 * at(eta) + at(eta - h)) / h^2, tolerance = 1e-4)
  # The weight is positive at every row (log Phi is concave), and stays finite
  # far in either tail.
  expect_true(all(pieces$weight > 0))
  far <- latents:::.mixture_probit_pieces(c(1, 0), c(1, 1), matrix(c(-40, 40), 2L, 1L))
  expect_true(all(is.finite(unlist(far))))
})

test_that("the ordered probit log probability is accurate in both tails", {
  a <- c(0.5, 9, -8, Inf, 1)
  b <- c(-0.5, 8, -9, 2, -Inf)
  value <- latents:::.ordinal_probit_log_probability(a, b)
  # Inside, and in either tail with the tail's own complement.
  expect_equal(value[1L], log(stats::pnorm(0.5) - stats::pnorm(-0.5)), tolerance = 1e-14)
  expect_equal(value[2L], log(stats::pnorm(-8) - stats::pnorm(-9)), tolerance = 1e-12)
  expect_equal(value[3L], log(stats::pnorm(-8) - stats::pnorm(-9)), tolerance = 1e-12)
  expect_equal(value[4L], stats::pnorm(-2, log.p = TRUE), tolerance = 1e-14)
  expect_equal(value[5L], stats::pnorm(1, log.p = TRUE), tolerance = 1e-14)
})

test_that("the ordered probit derivatives are those of its log probability", {
  spec <- list(y = c(1, 2, 3, 2, 1), n_categories = 3L, link = "probit")
  params <- list(thresholds = matrix(c(-0.6, 0.7, -0.2, 1.4), 2L, 2L))
  eta <- matrix(c(0.3, -1, 2, 0.1, -0.4, 1.2, 0.5, -2, 0.8, 0), 5L, 2L)
  pieces <- latents:::.ordinal_derivatives(spec, params, eta)
  bounds <- latents:::.ordinal_bounds(spec, params, eta)
  at <- function(a, b) latents:::.ordinal_probit_log_probability(a, b)
  h <- 1e-5
  # Only finite bounds move; an infinite one contributes nothing.
  shift <- function(m) ifelse(is.finite(m), h, 0)
  expect_equal(pieces$upper, (at(bounds$upper + shift(bounds$upper), bounds$lower) -
                                at(bounds$upper - shift(bounds$upper), bounds$lower)) /
                 ifelse(is.finite(bounds$upper), 2 * h, 1), tolerance = 1e-8)
  expect_equal(pieces$lower, (at(bounds$upper, bounds$lower + shift(bounds$lower)) -
                                at(bounds$upper, bounds$lower - shift(bounds$lower))) /
                 ifelse(is.finite(bounds$lower), 2 * h, 1), tolerance = 1e-8)
  expect_equal(pieces$upper_lower,
               (at(bounds$upper + shift(bounds$upper), bounds$lower + shift(bounds$lower)) -
                  at(bounds$upper + shift(bounds$upper), bounds$lower - shift(bounds$lower)) -
                  at(bounds$upper - shift(bounds$upper), bounds$lower + shift(bounds$lower)) +
                  at(bounds$upper - shift(bounds$upper), bounds$lower - shift(bounds$lower))) /
                 ifelse(is.finite(bounds$upper) & is.finite(bounds$lower), 4 * h^2, 1),
               tolerance = 1e-4)
})

test_that("the analytic scores of probit and nominal mixtures are the numerical gradient", {
  skip_if_not_installed("numDeriv")
  fits <- list(
    binomial_probit = short_fit(u ~ wave, probit_panel(), 2, family = "binomial",
                                link = "probit", id = "id", class_level = "group", tol = 1e-14),
    ordinal_probit = short_fit(y ~ x, ordinal_probit_rows(), 2, family = "ordinal",
                               link = "probit", tol = 1e-14),
    nominal_common = short_fit(y ~ x + z, nominal_rows(), 2, family = "nominal",
                               common = "z", tol = 1e-14),
    nominal_group = short_fit(y ~ wave, nominal_panel(), 2, family = "nominal",
                              id = "id", class_level = "group", tol = 1e-14))
  invisible(Map(expect_scores_are_gradient, fits, names(fits)))
})

test_that("a nominal fit does not depend on which category is the reference", {
  data <- nominal_rows()
  fit <- mixture_regression(y ~ x + z, data, 2, family = "nominal", common = "z",
                            n_starts = 3, seed = 1, tol = 1e-11, vcov_type = "none")
  # The same model with c as the reference: each contrast against c is the
  # contrast against a less c's, and a's is minus c's.
  data$y <- factor(data$y, levels = c("c", "a", "b"))
  template <- short_fit(y ~ x + z, data, 2, family = "nominal", common = "z")
  against_c <- function(values, term) {
    c(-values[sprintf("c:%s", term)],
      values[sprintf("b:%s", term)] - values[sprintf("c:%s", term)])
  }
  moved <- template$params
  moved$beta[] <- vapply(seq_len(2L), function(k) {
    v <- fit$params$beta[, k]
    c(against_c(v, "(Intercept)"), against_c(v, "x"))[c(1L, 3L, 2L, 4L)]
  }, numeric(4L))
  moved$common[] <- against_c(fit$params$common, "z")
  moved$gamma <- fit$params$gamma
  # The rows of moved$beta are a:(Intercept), a:x, b:(Intercept), b:x.
  expect_identical(rownames(moved$beta), c("a:(Intercept)", "a:x", "b:(Intercept)", "b:x"))
  value <- latents:::.mixture_expectation(template$spec, moved)
  expect_equal(value$log_likelihood, as.numeric(logLik(fit)), tolerance = 1e-12)
  # And it is the maximum there too: its score is zero.
  score <- colSums(latents:::.mixture_unit_scores(template$spec, moved, value))
  expect_lt(max(abs(score)), 1e-4)
})

test_that("a two-category nominal outcome is the binary logit, and probit outcomes reverse", {
  panel <- probit_panel()
  panel$category <- factor(c("no", "yes")[panel$u + 1L])
  logit <- mixture_regression(u ~ wave, panel, 2, family = "binomial", id = "id",
                              class_level = "group", n_starts = 3, seed = 1, tol = 1e-11,
                              vcov_type = "none")
  nominal <- mixture_regression(category ~ wave, panel, 2, family = "nominal", id = "id",
                                class_level = "group", n_starts = 3, seed = 1, tol = 1e-11,
                                vcov_type = "none")
  expect_equal(as.numeric(logLik(nominal)), as.numeric(logLik(logit)), tolerance = 1e-9)
  expect_equal(unname(nominal$params$beta), unname(logit$params$beta), tolerance = 1e-5)
  # Probit: the complementary outcome has the same likelihood and negated
  # coefficients; an ordered probit of two categories is the binary probit,
  # its threshold minus the intercept.
  probit <- mixture_regression(u ~ wave, panel, 2, family = "binomial", link = "probit", id = "id",
                               class_level = "group", n_starts = 3, seed = 1, tol = 1e-11,
                               vcov_type = "none")
  panel$reversed <- 1L - panel$u
  reversed <- mixture_regression(reversed ~ wave, panel, 2, family = "binomial", link = "probit",
                                 id = "id", class_level = "group", n_starts = 3, seed = 1,
                                 tol = 1e-11, vcov_type = "none")
  expect_equal(as.numeric(logLik(reversed)), as.numeric(logLik(probit)), tolerance = 1e-9)
  expect_equal(unname(reversed$params$beta), -unname(probit$params$beta), tolerance = 1e-5)
  ordered <- mixture_regression(u ~ wave, panel, 2, family = "ordinal", link = "probit", id = "id",
                                class_level = "group", n_starts = 3, seed = 1, tol = 1e-11,
                                vcov_type = "none")
  expect_equal(as.numeric(logLik(ordered)), as.numeric(logLik(probit)), tolerance = 1e-9)
  expect_equal(unname(ordered$params$thresholds[1L, ]), -unname(probit$params$beta[1L, ]),
               tolerance = 1e-5)
  expect_equal(unname(ordered$params$beta[1L, ]), unname(probit$params$beta[2L, ]),
               tolerance = 1e-5)
})

test_that("probit and nominal fits have the parameters and tables their models say", {
  probit <- mixture_regression(y ~ x, ordinal_probit_rows(), 2, family = "ordinal",
                               link = "probit", n_starts = 2, seed = 1)
  expect_identical(probit$spec$link, "probit")
  expect_identical(as.integer(probit$n_parameters), 7L)
  coefficients <- get_results(probit, "coefficients")
  # A probit slope has no ratio scale.
  expect_false("exp_estimate" %in% names(coefficients))
  expect_match(capture.output(print(probit))[1L], "ordinal (probit)", fixed = TRUE)
  # A logit fit records no link: its specification is the one it always was.
  logit <- mixture_regression(y ~ x, ordinal_probit_rows(), 1, family = "ordinal")
  expect_null(logit$spec$link)
  nominal <- mixture_regression(y ~ x + z, nominal_rows(), 2, family = "nominal",
                                common = "z", n_starts = 2, seed = 1)
  # Two classes x (intercept, x) x 2 categories, z shared per category, one class logit.
  expect_identical(as.integer(nominal$n_parameters), 11L)
  table <- as.data.frame(get_results(nominal, "coefficients"))
  expect_identical(names(table)[1:3], c("class", "category", "term"))
  expect_identical(table$category, c(rep(c("b", "b", "c", "c"), 2L), "b", "c"))
  expect_identical(table$class, c(rep("class_1", 4L), rep("class_2", 4L), "common", "common"))
  expect_identical(is.na(table$exp_estimate), table$term == "(Intercept)")
  expect_equal(table$exp_estimate[!is.na(table$exp_estimate)],
               exp(table$estimate[!is.na(table$exp_estimate)]), tolerance = 1e-14)
})

test_that("nominal predictions are category probabilities that sum to one", {
  data <- nominal_rows()
  fit <- mixture_regression(y ~ x + z, data, 2, family = "nominal", common = "z",
                            n_starts = 2, seed = 1)
  by_class <- as.data.frame(predict(fit, type = "probabilities"))
  expect_identical(names(by_class), c("row", "class", "category", "prior", "probability"))
  expect_identical(nrow(by_class), nrow(data) * 2L * 3L)
  sums <- tapply(by_class$probability, list(by_class$row, by_class$class), sum)
  expect_equal(as.vector(sums), rep(1, length(sums)), tolerance = 1e-12)
  expect_identical(as.data.frame(predict(fit, type = "class_response")), by_class)
  mixed <- as.data.frame(predict(fit))
  expect_identical(names(mixed), c("row", "category", "probability"))
  # The class mixture: each row's prior-weighted average of its classes'.
  weighted <- tapply(by_class$prior * by_class$probability,
                     list(by_class$row, by_class$category), sum)
  expect_equal(mixed$probability, as.vector(t(weighted)), tolerance = 1e-12)
  # New data, and the posterior of new rows with their outcome.
  fresh <- data[1:5, ]
  expect_identical(nrow(as.data.frame(predict(fit, newdata = fresh))), 15L)
  expect_identical(nrow(as.data.frame(predict(fit, newdata = fresh, type = "posterior"))), 5L)
  fitted <- as.data.frame(get_results(fit, "fitted"))
  expect_identical(names(fitted), c("row", "observed", "fitted", "fitted_modal",
                                    "probability", "class"))
  expect_true(all(fitted$fitted %in% c("a", "b", "c")))
  expect_true(all(fitted$probability > 0 & fitted$probability < 1))
})

test_that("simulated nominal and probit outcomes refit, and the plots draw", {
  skip_if_not_installed("ggplot2")
  data <- nominal_rows()
  fit <- mixture_regression(y ~ x, data, 2, family = "nominal", n_starts = 2, seed = 1)
  drawn <- simulate(fit, nsim = 2, seed = 3)
  expect_s3_class(drawn$sim_1, "factor")
  expect_identical(levels(drawn$sim_1), c("a", "b", "c"))
  expect_identical(simulate(fit, seed = 3)$sim_1, drawn$sim_1)
  data$y <- drawn$sim_1
  expect_s3_class(mixture_regression(y ~ x, data, 2, family = "nominal", n_starts = 1, seed = 1,
                                     vcov_type = "none"),
                  "latents_mixture_regression")
  # Text outcomes come back as text.
  panel <- nominal_panel()
  grouped <- mixture_regression(y ~ wave, panel, 2, family = "nominal", id = "id",
                                class_level = "group", n_starts = 2, seed = 1)
  expect_type(simulate(grouped, seed = 1)$sim_1, "character")
  expect_s3_class(plot(fit), "ggplot")
  expect_s3_class(plot(fit, what = "coefficients"), "ggplot")
  # A nominal outcome has no mean trajectory: the default view of a grouped
  # fit is its category probabilities, and the trajectory views are refused.
  expect_s3_class(plot(grouped), "ggplot")
  expect_s3_class(plot(grouped, what = "classification"), "ggplot")
  expect_error(plot(grouped, what = "trajectories"), class = "latents_bad_argument")
  probit <- mixture_regression(u ~ wave, probit_panel(), 2, family = "binomial", link = "probit",
                               id = "id", class_level = "group", n_starts = 2, seed = 1)
  expect_true(all(simulate(probit, seed = 1)$sim_1 %in% 0:1))
  expect_s3_class(plot(probit), "ggplot")
  # Its trajectories are pnorm of the class's linear predictor.
  band <- latents:::.trajectory_band(probit, data.frame(wave = 0:4),
                                     latents:::.mixture_resolve_inference(probit, NULL), 0.95)
  linear <- probit$params$beta["(Intercept)", "class_1"] + probit$params$beta["wave", "class_1"] * 0:4
  expect_equal(band$estimate[band$class == "class_1"], stats::pnorm(linear), tolerance = 1e-12)
  expect_true(all(band$conf_low < band$estimate & band$estimate < band$conf_high))
})

test_that("probit and nominal models that cannot be fitted are refused by class", {
  data <- nominal_rows()
  expect_error(mixture_regression(x ~ z, data, 2, family = "poisson", link = "probit"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, 2, family = "nominal", link = "probit"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x + offset(z), data, 2, family = "nominal"),
               class = "latents_bad_argument")
  data$score <- data$x
  expect_error(mixture_regression(score ~ z, data, 2, family = "nominal"),
               class = "latents_bad_data")
  # One outcome per row: no predictors, or two categories, does not identify.
  expect_error(mixture_regression(y ~ 1, data, 2, family = "nominal"),
               class = "latents_not_identified")
  data$pair <- factor(ifelse(data$y == "a", "a", "other"))
  expect_error(mixture_regression(pair ~ x, data, 2, family = "nominal"),
               class = "latents_not_identified")
  fit <- mixture_regression(y ~ x, nominal_rows(), 1, family = "nominal", vcov_type = "none")
  unseen <- nominal_rows()[1:3, ]
  unseen$y <- factor(c("a", "b", "d"))
  expect_error(predict(fit, newdata = unseen, type = "posterior"), class = "latents_bad_data")
  probit <- mixture_regression(u ~ wave, probit_panel(), 1, family = "binomial", link = "probit",
                               vcov_type = "none")
  expect_error(predict(probit, type = "probabilities"), class = "latents_bad_argument")
})
