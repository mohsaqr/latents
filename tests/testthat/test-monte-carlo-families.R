# monte_carlo() from the fits of the other engines (R/monte-carlo-families.R):
# mixture regressions, growth mixtures, survival and joint models, regressions
# with several outcomes, mixtures with random effects of clusters, factor
# mixtures of other kinds and transition models in continuous time or with
# random logits. The population is the fit, a data set is one draw of
# simulate(), and the refit is the fit's own call on that data set.

skip_on_cran()

mcf_quiet <- function(expr) {
  suppressMessages(withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  }))
}

# What every study of these families has: rows named by the coefficients of
# coef(), the population values those coefficients, one fit per replication.
# (A coefficient coded against a reference class has no row when every
# replication's classes were renamed.)
expect_family_study <- function(study, fit, reps) {
  expect_s3_class(study, "latents_monte_carlo")
  table <- as.data.frame(study)
  expect_gt(nrow(table), 0)
  expect_true(all(table$coefficient %in% names(coef(fit))))
  expect_equal(table$population, unname(coef(fit)[table$coefficient]))
  candidates <- get_candidates(study)
  expect_identical(nrow(candidates), as.integer(reps))
  expect_true(all(candidates$fitted))
  expect_true(all(is.finite(candidates$bic[candidates$valid])))
  expect_true(any(candidates$aligned %in% TRUE))
  expect_true(all(table$n_estimates <= reps))
  expect_true(any(is.finite(table$se_average)))
  expect_true(all(is.na(table$coverage) | (table$coverage >= 0 & table$coverage <= 1)))
  invisible(table)
}

mcf_regression_rows <- function(n = 300L, seed = 1L) {
  withr::with_seed(seed, {
    k <- stats::rbinom(n, 1L, 0.4) + 1L
    x <- stats::rnorm(n)
    data.frame(x = x, y = c(0, 4)[k] + c(1, -1)[k] * x + stats::rnorm(n, sd = 0.7))
  })
}

mcf_growth_rows <- function(n = 120L, seed = 21L) {
  withr::with_seed(seed, {
    k <- ifelse(stats::runif(n) < 0.6, 1L, 2L)
    u <- stats::rnorm(n, sd = 0.5)
    long <- expand.grid(time = 0:3, id = seq_len(n))
    long$y <- c(0, 4)[k[long$id]] + c(1, -0.5)[k[long$id]] * long$time + u[long$id] +
      stats::rnorm(nrow(long), sd = 0.8)
    long[c("id", "time", "y")]
  })
}

test_that("the classes a coefficient is a class's own under are read from the names", {
  names <- c("coefficient.class_1.x", "coefficient.class_2.x", "log_sigma.all",
             "membership.class_2.(Intercept)", "transition.profile_1->profile_2.(Intercept)",
             "transition.profile_2->profile_1.(Intercept)", "initial.profile_1.(Intercept)",
             "group_class_1.mean")
  expect_identical(.mc_family_reference_coded(names, 2L),
                   c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE))
  expect_identical(.mc_family_reference_coded(names, 1L), rep(FALSE, length(names)))
  three <- c("mean.class_1", "mean.class_2", "mean.class_3", "sd.class_1", "sd.class_2")
  expect_identical(.mc_family_reference_coded(three, 3L), c(FALSE, FALSE, FALSE, TRUE, TRUE))
})

test_that("a mixture regression is studied from the population values and recovers them", {
  data <- mcf_regression_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, n_starts = 3, seed = 1)
  study <- mcf_quiet(monte_carlo(fit, reps = 40, seed = 11))
  table <- expect_family_study(study, fit, 40)
  expect_identical(table$coefficient, names(coef(fit)))
  expect_true(study$models$population_start)
  expect_identical(study$settings$n_units, nrow(data))
  candidates <- get_candidates(study)
  expect_gte(sum(candidates$aligned %in% TRUE), 38)
  expect_true(all(table$n_estimates >= 38))
  # Bias within four Monte Carlo standard errors; coverage of the 95%
  # intervals at 0.75 or more in every parameter with 40 replications.
  expect_true(all(abs(table$bias) < 4 * table$sd / sqrt(table$n_estimates)))
  expect_true(all(table$coverage >= 0.75))
  expect_true(all(table$se_ratio > 0.6 & table$se_ratio < 1.6))
  # The same study from the same seed, and on the same streams whatever ran
  # before.
  again <- mcf_quiet(monte_carlo(fit, reps = 40, seed = 11))
  expect_identical(as.data.frame(again), table)
  random <- mcf_quiet(monte_carlo(fit, reps = 3, seed = 11, starts = "random"))
  expect_false(random$models$population_start)
  expect_family_study(random, fit, 3)
})

test_that("a class enumeration study refits the call with each number of classes", {
  data <- mcf_regression_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, n_starts = 3, seed = 1)
  study <- mcf_quiet(monte_carlo(fit, reps = 4, n_classes = 1:2, seed = 3))
  candidates <- get_candidates(study)
  expect_identical(candidates$model, rep(c("k1", "k2"), 4L))
  expect_true(all(candidates$n_parameters[candidates$model == "k1"] == 3L))
  expect_true(all(candidates$n_parameters[candidates$model == "k2"] == 7L))
  best <- get_best(study)
  expect_identical(best$chosen[best$criterion == "bic" & best$model == "k2"], 4L)
})

test_that("growth mixtures with normal and with integrated random effects are studied", {
  data <- mcf_growth_rows()
  growth <- mcf_quiet(mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                                         class_level = "group", random = ~ 1,
                                         n_starts = 3, seed = 1))
  expect_s3_class(growth, "latents_growth_mixture")
  study <- mcf_quiet(monte_carlo(growth, reps = 3, seed = 2))
  expect_family_study(study, growth, 3)
  expect_true(study$models$population_start)
  expect_identical(study$settings$n_units, 120L)

  binary <- data
  binary$y <- as.integer(data$y > stats::median(data$y))
  integrated <- mcf_quiet(mixture_regression(y ~ time, binary, n_classes = 2,
                                             family = "binomial", id = "id",
                                             class_level = "group", random = "intercept",
                                             n_starts = 2, seed = 1))
  expect_s3_class(integrated, "latents_growth_integrated")
  study <- mcf_quiet(monte_carlo(integrated, reps = 3, seed = 2))
  expect_family_study(study, integrated, 3)
  expect_true(study$models$population_start)
})

test_that("a two-part growth mixture is studied", {
  data <- withr::with_seed(5, {
    n <- 120L
    class <- sample(1:2, n, TRUE, c(0.65, 0.35))
    effect <- stats::rnorm(n, sd = 0.7)
    out <- data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n))
    person <- out$id
    any_amount <- stats::rbinom(nrow(out), 1L, stats::plogis(
      c(-0.5, 1.5)[class[person]] + c(0.4, -0.2)[class[person]] * out$time + effect[person]))
    log_amount <- c(0.5, 2.5)[class[person]] + c(0.3, -0.1)[class[person]] * out$time +
      0.5 * effect[person] + stats::rnorm(nrow(out), 0, 0.6)
    out$y <- ifelse(any_amount == 1L, exp(log_amount), 0)
    out
  })
  fit <- mcf_quiet(mixture_regression(
    y ~ time, data, n_classes = 2, family = "two_part", id = "id", class_level = "group",
    random = "intercept", random_covariance = "equal", variance = "equal", n_starts = 2,
    seed = 1, integration_points = 7))
  study <- mcf_quiet(monte_carlo(fit, reps = 2, seed = 4))
  expect_family_study(study, fit, 2)
})

test_that("survival mixtures in continuous and discrete time are studied", {
  data <- withr::with_seed(11, {
    n <- 400L
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    k <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.2 + z))
    event <- stats::rweibull(n, shape = c(2, 1.5)[k], scale = exp(c(2.2, 0.6)[k] - 0.3 * x))
    censor <- stats::runif(n, 3, 14)
    data.frame(time = pmin(event, censor), event = as.numeric(event <= censor), x = x, z = z)
  })
  fit <- mcf_quiet(mixture_regression(Surv(time, event) ~ x, data, n_classes = 2,
                                      family = "weibull", membership = ~ z, n_starts = 3,
                                      seed = 1))
  expect_s3_class(fit, "latents_survival_mixture")
  study <- mcf_quiet(monte_carlo(fit, reps = 20, seed = 5))
  table <- expect_family_study(study, fit, 20)
  # A refit starts from the population values and keeps their classes, so
  # no replication's classes are renamed and every coefficient, the
  # membership logits against the first class too, is summarised over every
  # replication: bias within four Monte Carlo standard errors. (From the
  # starts of the call the two classes, of nearly equal size, changed places
  # in 10 of 20 replications, and the membership intercept of the other 10
  # averaged -0.14 beside a population value of 0.08; mini-ci run
  # 20261223-124042-latents-p6-warm.)
  expect_true(study$models$population_start)
  expect_false(any(get_candidates(study)$relabelled %in% TRUE))
  expect_identical(table$coefficient, names(coef(fit)))
  expect_true(all(table$n_estimates == 20L & table$n_excluded == 0L))
  expect_true(all(abs(table$bias) < 4 * table$sd / sqrt(table$n_estimates)))
  expect_true(all(table$coverage >= 0.6))

  periods <- withr::with_seed(1, {
    n <- 300L
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.8 * z))
    hazard <- stats::plogis(outer(c(-1.2, 1)[class] + 0.6 * x, c(-1.5, -1.2, -1, -0.8), "+"))
    occurred <- matrix(stats::runif(n * 4L) < hazard, n)
    first <- apply(occurred, 1L, function(row) if (any(row)) which(row)[[1L]] else 5L)
    last_seen <- ifelse(stats::runif(n) < 0.2, sample(3L, n, replace = TRUE), 4L)
    data.frame(period = pmin(first, last_seen), event = as.integer(first <= last_seen),
               x = x, z = z)
  })
  discrete <- mcf_quiet(mixture_regression(
    Surv(period, event) ~ x, periods, n_classes = 2, family = "discrete_survival",
    membership = ~ z, n_starts = 2, seed = 1))
  expect_s3_class(discrete, "latents_discrete_survival")
  study <- mcf_quiet(monte_carlo(discrete, reps = 3, seed = 6))
  expect_family_study(study, discrete, 3)
  expect_identical(study$settings$n_units, nrow(periods))
})

test_that("a joint model of a trajectory and a time to an event is studied", {
  data <- withr::with_seed(3, {
    n <- 140L
    x <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, 0.4)
    intercept <- stats::rnorm(n)
    event_time <- stats::rweibull(n, shape = c(2, 1.5)[class],
                                  scale = exp(c(2.2, 1.2)[class] - 0.3 * x))
    censoring <- stats::runif(n, 4, 9)
    years <- pmin(event_time, censoring)
    long <- do.call(rbind, lapply(0:4, function(visit) {
      data.frame(id = seq_len(n), visit = visit, x = x, years = years,
                 died = as.numeric(event_time <= censoring),
                 y = c(10, 14)[class] + intercept + c(-0.2, -1.2)[class] * visit +
                   stats::rnorm(n))
    }))
    long <- long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
    long <- long[order(long$id, long$visit), , drop = FALSE]
    rownames(long) <- NULL
    long
  })
  fit <- mcf_quiet(mixture_regression(
    list(score = y ~ visit, event = Surv(years, died) ~ x), data = data, n_classes = 2,
    family = "weibull", id = "id", class_level = "group", random = ~ 1, n_starts = 2,
    seed = 1))
  expect_s3_class(fit, "latents_joint_survival")
  study <- mcf_quiet(monte_carlo(fit, reps = 2, seed = 7))
  expect_family_study(study, fit, 2)
  expect_identical(study$settings$n_units, 140L)
})

test_that("a regression with several outcomes is studied and recovers its coefficients", {
  data <- withr::with_seed(11, {
    n <- 400L
    k <- 1L + stats::rbinom(n, 1L, 0.45)
    x <- stats::rnorm(n)
    data.frame(x = x, y = c(0, 4)[k] + c(1, -0.5)[k] * x + stats::rnorm(n, sd = 0.8),
               count = stats::rpois(n, exp(c(0.2, 1.4)[k] + 0.3 * x)),
               binary = stats::rbinom(n, 1L, stats::plogis(c(-1, 1.2)[k] + 0.5 * x)))
  })
  fit <- mcf_quiet(mixture_regression(
    list(y ~ x, count ~ x, binary ~ x), data, n_classes = 2,
    family = c("gaussian", "poisson", "binomial"), n_starts = 3, seed = 1))
  expect_s3_class(fit, "latents_multivariate_regression")
  study <- mcf_quiet(monte_carlo(fit, reps = 20, seed = 8))
  table <- expect_family_study(study, fit, 20)
  own <- table[!grepl("^membership", table$coefficient), ]
  expect_identical(nrow(own), 14L)
  expect_true(all(own$n_estimates >= 18L))
  expect_true(all(abs(own$bias) < 4 * own$sd / sqrt(own$n_estimates)))
  expect_true(all(own$coverage >= 0.6))
})

test_that("mixtures with random effects of clusters are studied", {
  data <- withr::with_seed(11, {
    n_clusters <- 40L
    cluster <- rep(seq_len(n_clusters), each = 8L)
    n <- length(cluster)
    x <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) < stats::plogis(-0.2 + 1.2 * stats::rnorm(n_clusters)[cluster]))
    data.frame(
      school = cluster, x = x,
      u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
      u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
      u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
      z = stats::rnorm(n, c(0, 2)[class]),
      y = c(0, 3)[class] + c(1, -0.5)[class] * x +
        0.8 * stats::rnorm(n_clusters)[cluster] + stats::rnorm(n))
  })
  items <- c("u1", "u2", "u3")
  profiles <- mcf_quiet(multilpa(data, c(items, "z"), "school", n_profiles = 2,
                                 categorical = items, random_membership = TRUE,
                                 n_starts = 2, seed = 1))
  expect_s3_class(profiles, "latents_multilevel_random")
  study <- mcf_quiet(monte_carlo(profiles, reps = 2, seed = 9))
  expect_family_study(study, profiles, 2)

  regression <- mcf_quiet(mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                             class_level = "observation",
                                             random = "intercept", n_starts = 2, seed = 1))
  expect_s3_class(regression, "latents_multilevel_random")
  study <- mcf_quiet(monte_carlo(regression, reps = 2, seed = 9))
  expect_family_study(study, regression, 2)
})

test_that("a two-level factor mixture is studied", {
  data <- withr::with_seed(3, {
    n_clusters <- 40L
    cluster <- rep(seq_len(n_clusters), each = 10L)
    share <- stats::plogis(stats::rnorm(n_clusters, -0.4, 1.3))[cluster]
    profile <- stats::rbinom(length(cluster), 1, share)
    factor <- stats::rnorm(length(cluster))
    level <- stats::rnorm(n_clusters, sd = 0.6)[cluster]
    noise <- function() stats::rnorm(length(cluster), sd = 0.5)
    data.frame(school = paste0("s", cluster),
               y1 = 3 * profile + level + 0.6 * factor + noise(),
               y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
               y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise())
  })
  fit <- mcf_quiet(fmm(data, c("y1", "y2", "y3"), n_profiles = 2, intercepts = "equal",
                       cluster = "school", n_starts = 2, seed = 1))
  expect_s3_class(fit, "latents_fmm_two_level")
  study <- mcf_quiet(monte_carlo(fit, reps = 2, seed = 10))
  expect_family_study(study, fit, 2)
})

test_that("a two-level factor mixture with covariates is studied", {
  data <- withr::with_seed(4, {
    n_clusters <- 40L
    cluster <- rep(seq_len(n_clusters), each = 10L)
    n <- length(cluster)
    size <- stats::rnorm(n_clusters)[cluster]
    age <- stats::rnorm(n)
    profile <- stats::rbinom(n, 1, stats::plogis(0.8 * age +
                                                   stats::rnorm(n_clusters)[cluster]))
    factor <- 0.4 * age + stats::rnorm(n)
    level <- 0.5 * size + stats::rnorm(n_clusters, sd = 0.6)[cluster]
    noise <- function() stats::rnorm(n, sd = 0.5)
    data.frame(school = cluster, size = size, age = age,
               y1 = 3 * profile + level + 0.6 * factor + noise(),
               y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
               y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise())
  })
  fit <- mcf_quiet(fmm(data, c("y1", "y2", "y3"), n_profiles = 2, profile_covariates = "age",
                       factor_regressions = c("factor_1 ~ age", "factor_1 ~ size"),
                       cluster = "school", n_starts = 2, seed = 1))
  expect_s3_class(fit, "latents_fmm_two_level")
  study <- mcf_quiet(monte_carlo(fit, reps = 2, seed = 10))
  expect_family_study(study, fit, 2)
  # Which class of clusters is which in a new draw is not settled.
  classes <- mcf_quiet(fmm(data, c("y1", "y2", "y3"), n_profiles = 2, cluster = "school",
                           n_group_classes = 2, n_starts = 2, seed = 1))
  expect_error(monte_carlo(classes, reps = 2, seed = 10),
               class = "latents_unsupported_simulation")
})

test_that("a continuous-time transition model is studied, at another sample size too", {
  data <- withr::with_seed(11, {
    n <- 150L
    do.call(rbind, lapply(seq_len(n), function(unit) {
      gaps <- sample(c(0.5, 1.5), 4L, replace = TRUE)
      state <- Reduce(function(previous, gap) {
        if (stats::runif(1L) < 1 - exp(-0.4 * gap)) 3L - previous else previous
      }, gaps, accumulate = TRUE, sample(1:2, 1L))
      data.frame(id = unit, time = cumsum(c(0, gaps)),
                 y1 = stats::rnorm(5L, c(0, 3)[state]), y2 = stats::rnorm(5L, c(0, -3)[state]))
    }))
  })
  fit <- mcf_quiet(lta(data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                       time_model = "continuous", n_starts = 2, seed = 1))
  expect_s3_class(fit, "multilpa_ct_lta")
  study <- mcf_quiet(monte_carlo(fit, reps = 3, seed = 12))
  expect_family_study(study, fit, 3)
  larger <- mcf_quiet(monte_carlo(fit, n = 200, reps = 2, seed = 12))
  expect_family_study(larger, fit, 2)
  expect_identical(larger$settings$n_units, 200L)
})

test_that("categorical and structural factor mixtures are studied", {
  binary <- withr::with_seed(11, {
    n <- 500L
    k <- stats::rbinom(n, 1L, 0.45)
    f <- stats::rnorm(n)
    answers <- vapply(1:6, function(item) {
      as.integer(stats::runif(n) < stats::plogis(0.8 * f + c(-1.5, 1.5)[k + 1L]))
    }, integer(n))
    stats::setNames(as.data.frame(answers), paste0("u", 1:6))
  })
  categorical <- mcf_quiet(fmm(binary, names(binary), n_profiles = 2,
                               categorical = names(binary), n_starts = 2, n_screen = 6,
                               seed = 3))
  expect_s3_class(categorical, "latents_fmm_categorical")
  study <- mcf_quiet(monte_carlo(categorical, reps = 2, seed = 13))
  expect_family_study(study, categorical, 2)

  continuous <- withr::with_seed(11, {
    n <- 300L
    x <- stats::rnorm(n)
    w <- stats::rnorm(n)
    high <- stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.9 * x))
    f <- 2.4 * high + 0.5 * w + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9, 0.6)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    stats::setNames(data.frame(y, x = x, w = w), c(paste0("y", 1:5), "x", "w"))
  })
  structural <- mcf_quiet(fmm(continuous, paste0("y", 1:5), n_profiles = 2,
                              intercepts = "equal", profile_covariates = "x",
                              factor_regressions = "factor_1 ~ w", n_starts = 4, seed = 1))
  expect_s3_class(structural, "latents_fmm_structural")
  study <- mcf_quiet(monte_carlo(structural, reps = 2, seed = 13))
  expect_family_study(study, structural, 2)
})

test_that("a transition model with random logits is studied", {
  data <- withr::with_seed(7, {
    n_clusters <- 30L
    n <- n_clusters * 6L
    school <- rep(seq_len(n_clusters), each = 6L)
    u <- stats::rnorm(n_clusters)[school]
    state <- matrix(NA_integer_, n, 3L)
    state[, 1L] <- 1L + stats::rbinom(n, 1L, 0.5)
    state[, 2L] <- ifelse(stats::runif(n) < stats::plogis(-1.2 + 0.8 * u), 3L - state[, 1L],
                          state[, 1L])
    state[, 3L] <- ifelse(stats::runif(n) < stats::plogis(-1.2 + 0.8 * u), 3L - state[, 2L],
                          state[, 2L])
    do.call(rbind, lapply(1:3, function(t) {
      data.frame(person = seq_len(n), school = school, wave = t,
                 y1 = stats::rnorm(n, c(0, 2)[state[, t]]),
                 y2 = stats::rnorm(n, c(0, 2)[state[, t]]),
                 y3 = stats::rnorm(n, c(0, -2)[state[, t]]))
    }))
  })
  fit <- mcf_quiet(lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
                       cluster = "school", random_logits = "transition", n_starts = 2,
                       seed = 1))
  expect_s3_class(fit, "multilpa_random_lta")
  study <- mcf_quiet(monte_carlo(fit, reps = 2, seed = 14))
  expect_family_study(study, fit, 2)
})

test_that("what a study of these families cannot refit or match is refused with its reason", {
  data <- mcf_growth_rows()
  data$g <- rep(c("a", "b"), length.out = 120L)[data$id]
  known <- mcf_quiet(mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                                        class_level = "group", known_class = "g",
                                        n_starts = 2, seed = 1))
  refusal <- expect_error(monte_carlo(known, reps = 2),
                          class = "latents_unsupported_simulation")
  expect_match(conditionMessage(refusal), "known class", fixed = TRUE)

  data$late <- -data$y + stats::rnorm(nrow(data))
  sequential <- mcf_quiet(mixture_regression(
    list(early = y ~ time, late = late ~ time), data, n_classes = c(2, 2), id = "id",
    class_level = "group", variance = "equal", n_starts = 2, seed = 1))
  refusal <- expect_error(monte_carlo(sequential, reps = 2),
                          class = "latents_unsupported_simulation")
  expect_match(conditionMessage(refusal), "class variable per outcome", fixed = TRUE)

  rows <- mcf_regression_rows()
  fit <- mixture_regression(y ~ x, rows, n_classes = 2, n_starts = 3, seed = 1)
  # The draws are on the fitted design.
  refusal <- expect_error(monte_carlo(fit, n = 100, reps = 2),
                          class = "latents_unsupported_simulation")
  expect_match(conditionMessage(refusal), "`n` must be NULL", fixed = TRUE)
  expect_error(monte_carlo(fit, reps = 2, missing_pattern = "observed"),
               class = "latents_bad_argument")
  one <- mixture_regression(y ~ x, rows, n_classes = 1)
  expect_error(monte_carlo(fit, reps = 2, analysis = list(one = one, two = fit),
                           lrt = c("one", "two")), class = "latents_bad_nesting")
  # A transformed outcome is no column a draw can replace.
  logged <- mixture_regression(exp(y / 10) ~ x, rows, n_classes = 2, n_starts = 3, seed = 1)
  refusal <- expect_error(monte_carlo(logged, reps = 2),
                          class = "latents_unsupported_simulation")
  expect_match(conditionMessage(refusal), "not a column of the data", fixed = TRUE)
  # A fit whose call names objects that are gone where the study is run.
  made_elsewhere <- (function() {
    hidden_rows <- rows
    mixture_regression(y ~ x, hidden_rows, n_classes = 2, n_starts = 3, seed = 1)
  })()
  refusal <- expect_error(monte_carlo(made_elsewhere, reps = 2),
                          class = "latents_unsupported_simulation")
  expect_match(conditionMessage(refusal), "cannot be evaluated", fixed = TRUE)
})
