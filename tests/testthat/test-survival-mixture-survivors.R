# The long-term-survivor class of the discrete-time survival mixture (GRO-19;
# Muthen & Masyn, 2005): mixture_regression(family = "discrete_survival",
# constraints = ), against the person-period logistic regression (one class)
# and the mixture likelihood written out here. Design and tolerances:
# equivalence/survival-leftovers/README.md.

skip_on_cran()

survivor_data <- function(seed = 61, n = 600, share = 0.35) {
  withr::with_seed(seed, {
    survivor <- stats::rbinom(n, 1L, share)
    x <- stats::rbinom(n, 1L, 0.5)
    # The period of the event of a susceptible person, whose hazard is the
    # same in every period; 7 stands for none in the six periods observed.
    event_period <- vapply(seq_len(n), function(person) {
      events <- stats::rbinom(6L, 1L, stats::plogis(-0.8 + 1.2 * x[[person]]))
      if (any(events == 1L)) which(events == 1L)[[1L]] else 7L
    }, integer(1))
    event_period[survivor == 1L] <- 7L
    data.frame(period = pmin(event_period, 6L), event = as.numeric(event_period <= 6L),
               x = x, survivor = survivor)
  })
}

# Class 2 never has the event: its period logits are fixed at -15 and its
# effect of x at 0. Class 1 has one hazard logit for every period. With a
# free logit per period the last one is told from the survivor share by the
# effect of x alone, and in this sample it runs to its bound (the first CI
# run: 12.1, on a flat likelihood), so no estimate could be compared there.
survivor_constraints <- data.frame(
  class = c(rep(1, 6), rep(2, 7)),
  term = c(paste0("period", 1:6), paste0("period", 1:6), "x"),
  value = c(rep(NA, 6), rep(-15, 6), 0),
  equal = c(rep("hazard", 6), rep(NA, 7)))

survivor_fit <- function(data) {
  mixture_regression(survival::Surv(period, event) ~ x, data, n_classes = 2,
                     family = "discrete_survival", constraints = survivor_constraints,
                     n_starts = 4, seed = 1)
}

# Minus the log likelihood: a susceptible class with one hazard logit and an
# effect of x, and a class with the hazard plogis(-15) in every period.
# theta: the logit, the effect, the logit of the survivor share.
survivor_objective <- function(data) {
  at_risk <- outer(data$period, 1:6, ">=")
  failed <- outer(data$period, 1:6, "==") & data$event == 1
  function(theta) {
    linear <- matrix(theta[[1L]] + theta[[2L]] * data$x, nrow(data), 6L)
    susceptible <- rowSums(at_risk * (failed * stats::plogis(linear, log.p = TRUE) +
                                        (!failed) * stats::plogis(-linear, log.p = TRUE)))
    never <- rowSums(at_risk * (failed * stats::plogis(-15, log.p = TRUE) +
                                  (!failed) * stats::plogis(15, log.p = TRUE)))
    share <- stats::plogis(theta[[3L]])
    -sum(log((1 - share) * exp(susceptible) + share * exp(never)))
  }
}

test_that("one class is the logistic regression of the person-period rows", {
  skip_if_not_installed("survival")
  data <- survivor_data()
  fit <- mixture_regression(survival::Surv(period, event) ~ x, data, n_classes = 1,
                            family = "discrete_survival")
  rows <- rep(seq_len(nrow(data)), data$period)
  at <- sequence(data$period)
  long <- data.frame(period = factor(at), x = data$x[rows],
                     event = as.numeric(at == data$period[rows] & data$event[rows] == 1))
  reference <- stats::glm(event ~ 0 + period + x, stats::binomial(), long,
                          control = stats::glm.control(epsilon = 1e-12))
  expect_equal(unname(stats::coef(fit)[sprintf("coefficient.class_1.%s",
                                               c(paste0("period", 1:6), "x"))]),
               unname(stats::coef(reference)), tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit)), as.numeric(stats::logLik(reference)),
               tolerance = 1e-8)
})

test_that("the long-term-survivor class maximizes the likelihood written out", {
  skip_if_not_installed("survival")
  data <- survivor_data()
  fit <- survivor_fit(data)
  expect_s3_class(fit, "latents_discrete_survival")
  expect_true(fit$converged)
  objective <- survivor_objective(data)
  reference <- stats::optim(c(-0.5, 1, -0.5), objective, method = "BFGS",
                            control = list(reltol = 1e-14, maxit = 2000L))
  expect_equal(as.numeric(stats::logLik(fit)), -reference$value, tolerance = 1e-8)
  estimates <- stats::coef(fit)
  expect_equal(unname(estimates[sprintf("coefficient.class_1.%s",
                                        c(paste0("period", 1:6), "x"))]),
               reference$par[c(rep(1L, 6), 2L)], tolerance = 1e-5)
  expect_equal(unname(estimates[sprintf("coefficient.class_2.%s",
                                        c(paste0("period", 1:6), "x"))]),
               c(rep(-15, 6), 0))
  shares <- get_results(fit, "classes")
  expect_equal(shares$share[[2L]], stats::plogis(reference$par[[3L]]), tolerance = 1e-5)
  # Seven fixed coefficients are not parameters and six logits are one: a
  # logit, an effect and a class share remain.
  expect_identical(attr(stats::logLik(fit), "df"), 3L)
  hazards <- get_results(fit, "hazards")
  expect_true(all(subset(hazards, class == "class_2")$hazard < 1e-6))
})

test_that("the survivor share is recovered", {
  skip_if_not_installed("survival")
  shares <- vapply(61:63, function(seed) {
    get_results(survivor_fit(survivor_data(seed)), "classes")$share[[2L]]
  }, numeric(1))
  expect_lt(abs(mean(shares) - 0.35), 0.08)
})

test_that("the survivor class does not depend on the order of the persons", {
  skip_if_not_installed("survival")
  data <- survivor_data()
  shuffled <- data[withr::with_seed(7, sample(nrow(data))), ]
  expect_equal(as.numeric(stats::logLik(survivor_fit(shuffled))),
               as.numeric(stats::logLik(survivor_fit(data))), tolerance = 1e-8)
})

test_that("a constraint on a term the hazard model lacks is refused", {
  skip_if_not_installed("survival")
  data <- survivor_data()
  expect_error(
    mixture_regression(survival::Surv(period, event) ~ x, data, n_classes = 2,
                       family = "discrete_survival",
                       constraints = data.frame(class = 2, term = "period9", value = -15)),
    class = "latents_bad_constraints")
})
