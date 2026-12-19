# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Mixture regression with several outcomes and parallel-process mixtures,
# mixture_regression(list(...)): the layers that test-multivariate-outcomes.R
# (Mplus, Latent GOLD, flexmix, nlme, lcmm) does not hold.
#
#   independent   the log likelihood written here in base R,
#                   L = prod_u sum_k pi_uk prod_j f_jk(y_uj),
#                 the Gaussian outcomes of a unit one multivariate normal
#                 (residual covariance between outcomes on a row, random
#                 effects that covary across the outcomes), a count Poisson
#                 and a binary outcome Bernoulli, from the fit's tables of
#                 natural parameters; the class posteriors by Bayes' rule
#   recovery      data drawn here in base R from known parameters, three seeds
#                 per design

mv_independent <- "independent: multivariate-outcome likelihood from the outcome densities, base R"
mv_recovery <- "independent: recovery of the parameters of data drawn in base R from the model"
mv_fit_covers <- c("mixture_regression()", "logLik.latents_multivariate_regression()")
mv_table_covers <- c("mixture_regression()", "get_results.latents_multivariate_regression()",
                     "as.data.frame.latents_multivariate_regression()")

mv_table <- function(fit, what) as.data.frame(get_results(fit, what))
mv_tables <- function(fit) names(get_results(fit, "all"))

# One value of a table: the row where every named column has the given value;
# `class` also matches a parameter shared by the classes ("all").
mv_value <- function(table, class, ..., column = "estimate") {
  conditions <- list(...)
  at <- table$class %in% c(class, "all") &
    Reduce(`&`, lapply(names(conditions), \(name) table[[name]] == conditions[[name]]), TRUE)
  stopifnot("one row of the table" = sum(at) == 1L)
  table[[column]][at]
}
# A covariance of the table (0 when the model has none), its two parameters
# in either order; `columns` are the columns that name the first and the second.
mv_covariance <- function(table, class, first, second, columns) {
  if (is.null(table)) return(0)
  if (!is.list(columns)) columns <- as.list(columns)
  matches <- function(a, b) {
    Reduce(`&`, Map(\(column, value) table[[column]] == value, unlist(columns), c(a, b)))
  }
  at <- table$class %in% c(class, "all") & table$parameter == "covariance" &
    (matches(first, second) | matches(second, first))
  stopifnot("at most one covariance row" = sum(at) <= 1L)
  if (any(at)) table$estimate[at] else 0
}

# The log density of one unit's rows in class `class`. `gaussian` names the
# Gaussian outcomes, `others` the families of the rest, `random` the random
# terms of every Gaussian outcome ("(Intercept)", `time`), `predictor` the
# predictor of every outcome.
mv_unit_density <- function(rows, class, tables, gaussian, others, random, predictor) {
  mean_of <- function(outcome) {
    mv_value(tables$coefficients, class, outcome = outcome, term = "(Intercept)") +
      mv_value(tables$coefficients, class, outcome = outcome, term = predictor) * rows[[predictor]]
  }
  n <- nrow(rows)
  normal <- if (length(gaussian) > 0L) {
    # Rows within outcomes: the covariance of the stacked residuals.
    residual <- vapply(gaussian, \(second) {
      vapply(gaussian, \(first) {
        if (identical(first, second)) {
          return(mv_value(tables$residual, class, outcome = first, parameter = "sd")^2)
        }
        mv_covariance(tables$residual, class, first, second, c("outcome", "with_outcome"))
      }, numeric(1))
    }, numeric(length(gaussian)))
    dim(residual) <- rep(length(gaussian), 2L)
    covariance <- kronecker(residual, diag(n))
    if (length(random) > 0L) {
      effects <- expand.grid(term = random, outcome = gaussian, stringsAsFactors = FALSE)
      between <- vapply(seq_len(nrow(effects)), \(second) {
        vapply(seq_len(nrow(effects)), \(first) {
          a <- c(effects$outcome[[first]], effects$term[[first]])
          b <- c(effects$outcome[[second]], effects$term[[second]])
          if (first == second) {
            return(mv_value(tables$random, class, parameter = "variance", outcome = a[[1L]],
                            term = a[[2L]]))
          }
          mv_covariance(tables$random, class, a, b,
                        list(c("outcome", "term"), c("with_outcome", "with_term")))
        }, numeric(1))
      }, numeric(nrow(effects)))
      one <- cbind(1, rows[[predictor]])[, seq_along(random), drop = FALSE]
      design <- kronecker(diag(length(gaussian)), one)
      covariance <- covariance + design %*% between %*% t(design)
    }
    root <- chol(covariance)
    deviation <- unlist(lapply(gaussian, \(outcome) rows[[outcome]] - mean_of(outcome)))
    scaled <- backsolve(root, deviation, transpose = TRUE)
    -0.5 * (length(deviation) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
  } else 0
  rest <- vapply(names(others), \(outcome) {
    switch(others[[outcome]],
      poisson = sum(stats::dpois(rows[[outcome]], exp(mean_of(outcome)), log = TRUE)),
      binomial = sum(stats::dbinom(rows[[outcome]], 1L, stats::plogis(mean_of(outcome)), log = TRUE)))
  }, numeric(1))
  normal + sum(rest)
}

mv_reference <- function(fit, data, unit, gaussian, others, random = character(),
                         predictor, membership = "(Intercept)", n_classes = 2L) {
  available <- mv_tables(fit)
  tables <- list(coefficients = mv_table(fit, "coefficients"),
                 residual = if ("residual" %in% available) mv_table(fit, "residual"),
                 random = if ("random" %in% available) mv_table(fit, "random"))
  units <- split(data, data[[unit]])
  log_density <- vapply(seq_len(n_classes), \(class) {
    vapply(units, mv_unit_density, numeric(1), class = sprintf("class_%d", class),
           tables = tables, gaussian = gaussian, others = others, random = random,
           predictor = predictor)
  }, numeric(length(units)))
  first <- data[!duplicated(data[[unit]]), ]
  first <- first[order(first[[unit]]), ]
  logits <- mv_table(fit, "membership")
  z <- cbind("(Intercept)" = 1, as.matrix(first[setdiff(membership, "(Intercept)")]))
  linear <- cbind(0, vapply(seq_len(n_classes)[-1L], \(class) {
    as.vector(z %*% vapply(colnames(z), \(term) {
      mv_value(logits, sprintf("class_%d", class), term = term)
    }, numeric(1)))
  }, numeric(nrow(first))))
  joint <- linear - log(rowSums(exp(linear))) + log_density
  top <- apply(joint, 1L, max)
  row_log <- top + log(rowSums(exp(joint - top)))
  list(log_likelihood = sum(row_log), posterior = exp(joint - row_log), unit = first[[unit]])
}

expect_mv <- function(fit, data, unit, label, ..., posterior_unit = unit) {
  reference <- mv_reference(fit, data, unit, ...)
  expect_reference(as.numeric(logLik(fit)), reference$log_likelihood,
                   reference = mv_independent, covers = mv_fit_covers,
                   tolerance = 1e-10, measure = "relative",
                   quantity = sprintf("log likelihood at the estimates, %s", label))
  assignments <- mv_table(fit, "assignments")
  assignments <- assignments[!duplicated(assignments[[posterior_unit]]), ]
  columns <- grep("^probability_class_", names(assignments), value = TRUE)
  ours <- as.matrix(assignments[match(reference$unit, assignments[[posterior_unit]]), columns])
  expect_reference(unname(ours), unname(reference$posterior), reference = mv_independent,
                   covers = mv_table_covers, tolerance = 1e-9,
                   quantity = sprintf("class posteriors of the units, %s", label))
}

# ---- independent code ---------------------------------------------------------

test_that("several outcomes of three families have the product of their densities", {
  mvreg <- utils::read.csv(reference_data(file.path("data", "multivariate-outcomes-mvreg.csv")))
  mvreg$row <- seq_len(nrow(mvreg))
  fit <- function(outcomes, families, ...) {
    mixture_regression(lapply(outcomes, \(outcome) stats::reformulate("x", outcome)), mvreg,
                       n_classes = 2, family = families, membership = ~ w, n_starts = 10,
                       seed = 1, tol = 1e-12, ...)
  }
  four <- c("y1", "y2", "count", "binary")
  families <- c("gaussian", "gaussian", "poisson", "binomial")
  rest <- c(count = "poisson", binary = "binomial")
  invisible(lapply(c("varying", "equal", "none"), \(covariance) {
    expect_mv(fit(four, families, residual_covariance = covariance), mvreg, "row",
              sprintf("four outcomes, residual covariance %s", covariance),
              gaussian = c("y1", "y2"), others = rest, predictor = "x",
              membership = c("(Intercept)", "w"))
  }))
  expect_mv(fit(c("count", "binary"), c("poisson", "binomial")), mvreg, "row",
            "a count and a binary outcome", gaussian = character(), others = rest,
            predictor = "x", membership = c("(Intercept)", "w"))
})

test_that("parallel processes have the multivariate normal density of their random effects", {
  parallel <- utils::read.csv(reference_data(file.path("data", "multivariate-outcomes-parallel.csv")))
  fit <- function(formulas, ...) {
    mixture_regression(formulas, parallel, n_classes = 2, id = "id", class_level = "group",
                       n_starts = 10, seed = 1, tol = 1e-12, ...)
  }
  two <- list(a ~ time, b ~ time)
  slopes <- fit(two, random = ~ 1 + time, random_cross_covariance = TRUE,
                random_covariance = "equal", variance = "equal")
  expect_mv(slopes, parallel, "id", "two processes, random intercepts and slopes, one covariance matrix",
            gaussian = c("a", "b"), others = character(), random = c("(Intercept)", "time"),
            predictor = "time")
  intercepts <- fit(two, random = "intercept", random_cross_covariance = TRUE,
                    random_covariance = "varying", variance = "varying")
  expect_mv(intercepts, parallel, "id", "two processes, random intercepts of each class",
            gaussian = c("a", "b"), others = character(), random = "(Intercept)",
            predictor = "time")
  count <- fit(list(a ~ time, b ~ time, count ~ time),
               family = c("gaussian", "gaussian", "poisson"))
  expect_mv(count, parallel, "id", "two Gaussian trajectories and a count, no random effects",
            gaussian = c("a", "b"), others = c(count = "poisson"), predictor = "time")
})

# ---- recovery -----------------------------------------------------------------

mv_seeded <- function(seed, draw) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  draw()
}

# Each estimate within four of its standard errors (the tables' own, from the
# observed information, compared with Mplus and Latent GOLD in
# test-multivariate-outcomes.R) of the generating parameter: a two-sided test
# at about 6e-5 per parameter, fixed before the first run. `rows` has the
# table, the generating class (any for a parameter of every class), the columns
# that name the row, and the truth; `fitted_class[g]` is the fit's class of
# generating class g.
expect_mv_recovered <- function(fit, rows, fitted_class, design, seed) {
  tables <- lapply(stats::setNames(nm = unique(vapply(rows, \(row) row$table, character(1)))),
                   \(what) mv_table(fit, what))
  invisible(lapply(rows, \(row) {
    class <- if (identical(row$table, "membership")) "class_2" else
      sprintf("class_%d", fitted_class[[row$class]])
    value <- function(column) {
      do.call(mv_value, c(list(tables[[row$table]], class), row$where, list(column = column)))
    }
    # A membership logit is the fit's class 2 against its class 1.
    sign <- if (identical(row$table, "membership") && fitted_class[[2L]] == 1L) -1 else 1
    error <- value("std_error")
    stopifnot("the compared parameter has a standard error" = is.finite(error))
    expect_reference(sign * value("estimate"), row$truth, reference = mv_recovery,
                     covers = mv_table_covers, tolerance = 4 * error,
                     quantity = sprintf("%s, %s, seed %d", design, row$label, seed),
                     note = "Four standard errors of the estimate (latents' observed information), fixed before the run.")
  }))
}
mv_row <- function(table, class, label, truth, ...) {
  list(table = table, class = class, label = label, truth = truth, where = list(...))
}
mv_seeds <- c(501L, 502L, 503L)

test_that("four outcomes of three families recover their parameters", {
  # n = 2000 rows: a Gaussian coefficient has a standard error near 0.03, a
  # Poisson or logit coefficient near 0.04 to 0.09, the membership slope 0.06.
  truth <- list(y1 = rbind(c(1, 0.5), c(-1, -0.5)), y2 = rbind(c(0, 0.3), c(2, 0.8)),
                count = rbind(c(0.1, 0.3), c(1.2, -0.2)), binary = rbind(c(-1, 1), c(1, -0.5)))
  rows <- c(
    unlist(lapply(names(truth), \(outcome) unlist(lapply(1:2, \(class) list(
      mv_row("coefficients", class, sprintf("%s intercept, class %d", outcome, class),
             truth[[outcome]][class, 1L], outcome = outcome, term = "(Intercept)"),
      mv_row("coefficients", class, sprintf("%s slope of x, class %d", outcome, class),
             truth[[outcome]][class, 2L], outcome = outcome, term = "x"))),
      recursive = FALSE)), recursive = FALSE),
    list(mv_row("residual", 1L, "residual sd of y1", 0.7, outcome = "y1", parameter = "sd"),
         mv_row("residual", 1L, "residual sd of y2", 0.9, outcome = "y2", parameter = "sd"),
         mv_row("residual", 1L, "residual covariance of y1 and y2", 0.4 * 0.7 * 0.9,
                parameter = "covariance"),
         mv_row("membership", 2L, "membership intercept", -0.4, term = "(Intercept)"),
         mv_row("membership", 2L, "membership slope of w", 0.7, term = "w")))
  invisible(lapply(mv_seeds, \(seed) {
    data <- mv_seeded(seed, \() {
      n <- 2000L
      x <- stats::rnorm(n)
      w <- stats::rnorm(n)
      class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.4 + 0.7 * w))
      mean <- function(outcome) truth[[outcome]][class, 1L] + truth[[outcome]][class, 2L] * x
      first <- stats::rnorm(n)
      second <- 0.4 * first + sqrt(1 - 0.4^2) * stats::rnorm(n)
      data.frame(x = x, w = w, y1 = mean("y1") + 0.7 * first, y2 = mean("y2") + 0.9 * second,
                 count = stats::rpois(n, exp(mean("count"))),
                 binary = stats::rbinom(n, 1L, stats::plogis(mean("binary"))))
    })
    fit <- mixture_regression(list(y1 ~ x, y2 ~ x, count ~ x, binary ~ x), data, n_classes = 2,
                              family = c("gaussian", "gaussian", "poisson", "binomial"),
                              membership = ~ w, residual_covariance = "equal", n_starts = 6,
                              seed = 1)
    coefficients <- mv_table(fit, "coefficients")
    first_is_one <- mv_value(coefficients, "class_1", outcome = "y1", term = "(Intercept)") >
      mv_value(coefficients, "class_2", outcome = "y1", term = "(Intercept)")
    expect_mv_recovered(fit, rows, if (first_is_one) 1:2 else 2:1,
                        "four outcomes, n = 2000", seed)
  }))
})

test_that("two parallel processes recover their parameters", {
  # 600 persons at 4 occasions: a trajectory intercept has a standard error
  # near 0.05, a random-intercept variance near 0.04.
  truth <- list(a = rbind(c(2, 0.6), c(4, -0.4)), b = rbind(c(1, 0.15), c(-1, 0.75)))
  rows <- c(
    unlist(lapply(names(truth), \(outcome) unlist(lapply(1:2, \(class) list(
      mv_row("coefficients", class, sprintf("%s intercept, class %d", outcome, class),
             truth[[outcome]][class, 1L], outcome = outcome, term = "(Intercept)"),
      mv_row("coefficients", class, sprintf("%s slope of time, class %d", outcome, class),
             truth[[outcome]][class, 2L], outcome = outcome, term = "time"))),
      recursive = FALSE)), recursive = FALSE),
    list(mv_row("residual", 1L, "residual sd of a", 0.5, outcome = "a", parameter = "sd"),
         mv_row("residual", 1L, "residual sd of b", 0.6, outcome = "b", parameter = "sd"),
         mv_row("random", 1L, "random intercept variance of a", 0.5, parameter = "variance",
                outcome = "a"),
         mv_row("random", 1L, "random intercept variance of b", 0.3, parameter = "variance",
                outcome = "b"),
         mv_row("random", 1L, "covariance of the random intercepts", 0.12,
                parameter = "covariance"),
         mv_row("membership", 2L, "membership intercept", log(0.45 / 0.55), term = "(Intercept)")))
  invisible(lapply(mv_seeds, \(seed) {
    data <- mv_seeded(seed, \() {
      n <- 600L
      class <- 1L + stats::rbinom(n, 1L, 0.45)
      effect_a <- sqrt(0.5) * stats::rnorm(n)
      # Covariance 0.12 with the intercept of a, variance 0.3.
      effect_b <- 0.12 / 0.5 * effect_a + sqrt(0.3 - 0.12^2 / 0.5) * stats::rnorm(n)
      long <- data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n))
      mean <- function(outcome) {
        truth[[outcome]][class[long$id], 1L] + truth[[outcome]][class[long$id], 2L] * long$time
      }
      long$a <- mean("a") + effect_a[long$id] + 0.5 * stats::rnorm(nrow(long))
      long$b <- mean("b") + effect_b[long$id] + 0.6 * stats::rnorm(nrow(long))
      long
    })
    fit <- mixture_regression(list(a ~ time, b ~ time), data, n_classes = 2, id = "id",
                              class_level = "group", random = "intercept",
                              random_cross_covariance = TRUE, random_covariance = "equal",
                              variance = "equal", n_starts = 6, seed = 1)
    coefficients <- mv_table(fit, "coefficients")
    first_is_one <- mv_value(coefficients, "class_1", outcome = "a", term = "(Intercept)") <
      mv_value(coefficients, "class_2", outcome = "a", term = "(Intercept)")
    expect_mv_recovered(fit, rows, if (first_is_one) 1:2 else 2:1,
                        "two parallel processes, 600 persons", seed)
  }))
})
