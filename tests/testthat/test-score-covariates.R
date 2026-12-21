# score_tests(fit, covariates = ): score tests and expected parameter changes
# of the omitted direct effects of named covariates on the indicators, in one
# class ("profile_k"), common to the classes ("shared", uniform DIF) and
# separate in every class ("varying", non-uniform DIF), for lpa(), lca() and
# lta(). Each statistic is compared with the Lagrange-multiplier statistic
# g' [I^-1]_22 g of a likelihood written out here with dbinom() / dnorm()
# (numDeriv gradient and Hessian of the larger model at the restricted
# estimates), and the EPC with the estimate of a refit of that likelihood.
# Kit with Latent GOLD and Mplus: equivalence/score-covariates/README.md.

sc_data <- function(seed = 20261221, n = 600, uniform = 0.9, varying = 1.2) {
  withr::with_seed(seed, {
    z <- stats::rnorm(n)
    g <- stats::rbinom(n, 1, 0.5)
    class <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.8 * z))
    items <- lapply(seq_len(5), function(j) {
      stats::rbinom(n, 1, stats::plogis(-1.5 + 3 * class + uniform * g * (j == 2) +
                                          varying * g * class * (j == 4)))
    })
    names(items) <- paste0("u", seq_len(5))
    scores <- lapply(seq_len(3), function(j) {
      stats::rnorm(n, 2 * class + 0.5 * uniform * g * (j == 2), 1 + 0.3 * class)
    })
    names(scores) <- paste0("y", seq_len(3))
    data.frame(items, scores, z = z, g = g)
  })
}
sc_panel <- function(seed = 20261223, n = 300, effect = 0.8) {
  withr::with_seed(seed, {
    state <- matrix(0L, n, 3L)
    state[, 1L] <- stats::rbinom(n, 1, 0.4)
    state[, 2L] <- stats::rbinom(n, 1, ifelse(state[, 1L] == 1L, 0.8, 0.25))
    state[, 3L] <- stats::rbinom(n, 1, ifelse(state[, 2L] == 1L, 0.8, 0.25))
    g <- stats::rbinom(n, 1, 0.5)
    panel <- do.call(rbind, lapply(seq_len(3), function(t) {
      w <- stats::rnorm(n)
      s <- state[, t]
      data.frame(id = seq_len(n), time = t,
                 u1 = stats::rbinom(n, 1, stats::plogis(-1.5 + 3 * s)),
                 u2 = stats::rbinom(n, 1, stats::plogis(-1.5 + 3 * s + effect * g)),
                 u3 = stats::rbinom(n, 1, stats::plogis(-1.5 + 3 * s + 0.6 * effect * w)),
                 u4 = stats::rbinom(n, 1, stats::plogis(-1.5 + 3 * s)),
                 y1 = stats::rnorm(n, 2 * s), y2 = stats::rnorm(n, 2 * s + 0.5 * effect * g),
                 g = g, w = w)
    }))
    # Rows in no particular order: the chain is rebuilt from id and time.
    panel[sample(nrow(panel)), ]
  })
}
sc_items <- paste0("u", seq_len(5))
sc_scores <- paste0("y", seq_len(3))
sc_lca <- function(data, ...) {
  quietly(lca(data, sc_items, n_classes = 2, n_starts = 3, seed = 1, tol = 1e-12,
              max_iter = 5000, ...))
}
sc_lpa <- function(data, model = "VVI", ...) {
  quietly(lpa(data, sc_scores, n_profiles = 2, model = model, n_starts = 3, seed = 1,
              tol = 1e-12, max_iter = 5000, ...))
}
sc_row <- function(table, class, covariate, indicator) {
  table <- as.data.frame(table)
  table[table$class == class & table$covariate == covariate & table$indicator == indicator, ]
}

# --- The models written out, two classes ----------------------------------
# `effect`: list(index, values, classes, varying); its coefficients are the
# last coordinates of `par` (one, or one per class when it varies).
sc_effect_of <- function(effect, free, k) {
  if (is.null(effect) || !k %in% effect$classes) return(0)
  free[[if (effect$varying) k else 1L]] * effect$values
}
# Binary items: `par` holds the logits of class 1 and of class 2.
sc_binary_density <- function(par, items, effect) {
  n_items <- ncol(items)
  free <- par[-seq_len(2L * n_items)]
  vapply(seq_len(2L), function(k) {
    eta <- matrix(par[(k - 1L) * n_items + seq_len(n_items)], nrow(items), n_items, byrow = TRUE)
    if (!is.null(effect)) {
      eta[, effect$index] <- eta[, effect$index] + sc_effect_of(effect, free, k)
    }
    exp(rowSums(stats::dbinom(items, 1, stats::plogis(eta), log = TRUE)))
  }, numeric(nrow(items)))
}
# Normal indicators: means of class 1 and 2, then log variances of class 1
# and 2 (or one set when `equal`).
sc_normal_density <- function(par, y, effect, equal = FALSE) {
  n_vars <- ncol(y)
  n_variances <- if (equal) n_vars else 2L * n_vars
  free <- par[-seq_len(2L * n_vars + n_variances)]
  vapply(seq_len(2L), function(k) {
    mean <- matrix(par[(k - 1L) * n_vars + seq_len(n_vars)], nrow(y), n_vars, byrow = TRUE)
    at <- 2L * n_vars + (if (equal) 0L else (k - 1L) * n_vars) + seq_len(n_vars)
    if (!is.null(effect)) {
      # The effect in one class alone is the slope over the class's residual
      # variance (Mplus's chart), in units of the fitted variance.
      chart <- if (length(effect$classes) == 1L) {
        exp(par[[at[[effect$index]]]]) / effect$fitted_variance[[k]]
      } else 1
      mean[, effect$index] <- mean[, effect$index] + chart * sc_effect_of(effect, free, k)
    }
    deviation <- matrix(exp(par[at] / 2), nrow(y), n_vars, byrow = TRUE)
    exp(rowSums(stats::dnorm(y, mean, deviation, log = TRUE)))
  }, numeric(nrow(y)))
}
# Classes regressed on `design` (a column of ones without covariates).
sc_mixture <- function(par, design, density) {
  n_structure <- ncol(design)
  share <- stats::plogis(drop(design %*% par[seq_len(n_structure)]))
  dens <- density(par[-seq_len(n_structure)])
  sum(log(share * dens[, 1L] + (1 - share) * dens[, 2L]))
}
# A two-state chain over three occasions: the logit of the initial state 1,
# then of staying in 1 and of moving from 2 to 1. `rows` holds the row of
# every person (rows) at every occasion (columns).
sc_chain <- function(par, rows, density) {
  dens <- density(par[-seq_len(3L)])
  start <- c(stats::plogis(par[[1L]]), 1 - stats::plogis(par[[1L]]))
  move <- rbind(c(stats::plogis(par[[2L]]), 1 - stats::plogis(par[[2L]])),
                c(stats::plogis(par[[3L]]), 1 - stats::plogis(par[[3L]])))
  forward <- matrix(start, nrow(rows), 2L, byrow = TRUE) * dens[rows[, 1L], ]
  forward <- (forward %*% move) * dens[rows[, 2L], ]
  forward <- (forward %*% move) * dens[rows[, 3L], ]
  sum(log(rowSums(forward)))
}
# The same chain with the initial state regressed on `start_design` and the
# moves out of each state (to the other one against staying) the same at
# every occasion (`n_moves = 1`) or separate at each (`n_moves = 2`).
sc_chain_regressed <- function(par, rows, density, start_design, n_moves) {
  n_start <- ncol(start_design)
  dens <- density(par[-seq_len(n_start + 2L * n_moves)])
  first <- stats::plogis(drop(start_design %*% par[seq_len(n_start)]))
  move_at <- function(s) {
    leave <- stats::plogis(par[n_start + (if (n_moves == 2L) 2L * (s - 1L) else 0L) + 1:2])
    rbind(c(1 - leave[[1L]], leave[[1L]]), c(leave[[2L]], 1 - leave[[2L]]))
  }
  forward <- cbind(first, 1 - first) * dens[rows[, 1L], ]
  forward <- (forward %*% move_at(1L)) * dens[rows[, 2L], ]
  forward <- (forward %*% move_at(2L)) * dens[rows[, 3L], ]
  sum(log(rowSums(forward)))
}
# The Lagrange-multiplier statistic of the last `size` coordinates, and the
# change they are expected to take: g' [I^-1]_22 g and [I^-1]_22 g.
sc_multiplier <- function(log_likelihood, restricted, size) {
  omitted <- length(restricted) + seq_len(size)
  # numDeriv steps a coordinate that is exactly zero by 1e-4 and halves it
  # four times, which leaves a second difference to about 1e-4 of its value;
  # the omitted coordinates are therefore moved to 1, where its step is 0.1.
  moved <- function(par) log_likelihood(replace(par, omitted, par[omitted] - 1))
  at <- c(restricted, rep(1, size))
  gradient <- numDeriv::grad(moved, at)[omitted]
  covariance <- solve(-numDeriv::hessian(moved, at))[omitted, omitted, drop = FALSE]
  list(statistic = drop(crossprod(gradient, covariance %*% gradient)),
       change = drop(covariance %*% gradient))
}
# The maximum of the larger model, from the restricted estimates.
sc_refit <- function(log_likelihood, restricted, size) {
  at <- c(restricted, numeric(size))
  freed <- stats::optim(at, log_likelihood, method = "BFGS",
                        control = list(fnscale = -1, maxit = 5000, reltol = 1e-14))
  stopifnot("the written-out refit converged" = freed$convergence == 0L)
  list(ratio = 2 * (freed$value - log_likelihood(at)),
       estimate = unname(freed$par[length(restricted) + seq_len(size)]))
}
sc_class_logits_of <- function(probabilities) {
  unlist(lapply(seq_len(2L), function(k) {
    vapply(probabilities, function(p) stats::qlogis(p[k, 2L]), numeric(1))
  }), use.names = FALSE)
}
sc_class_logits <- function(fit) sc_class_logits_of(fit$response_probabilities[fit$vars])
sc_profile_parameters <- function(fit, equal = FALSE) {
  variances <- if (equal) log(fit$variances[1L, ]) else c(log(fit$variances[1L, ]),
                                                           log(fit$variances[2L, ]))
  unname(c(fit$means[1L, ], fit$means[2L, ], variances))
}
sc_scopes <- list(profile_1 = list(classes = 1L, varying = FALSE),
                  profile_2 = list(classes = 2L, varying = FALSE),
                  shared = list(classes = 1:2, varying = FALSE),
                  varying = list(classes = 1:2, varying = TRUE))
# Every scope of one covariate and indicator against the multiplier statistic.
sc_expect_multiplier <- function(table, log_likelihood_of, restricted, covariate, indicator,
                                 index, values, tolerance = 1e-4, fitted_variance = NULL) {
  invisible(lapply(names(sc_scopes), function(scope) {
    effect <- c(sc_scopes[[scope]], list(index = index, values = values,
                                         fitted_variance = fitted_variance))
    size <- if (effect$varying) 2L else 1L
    expected <- sc_multiplier(log_likelihood_of(effect), restricted, size)
    ours <- sc_row(table, scope, covariate, indicator)
    expect_identical(nrow(ours), 1L)
    expect_identical(ours$df, size)
    expect_equal(ours$statistic, expected$statistic, tolerance = tolerance,
                 label = sprintf("score of %s ~ %s, %s", indicator, covariate, scope))
    if (size == 1L) {
      expect_equal(ours$epc, expected$change, tolerance = tolerance,
                   label = sprintf("EPC of %s ~ %s, %s", indicator, covariate, scope))
      expect_equal(ours$epc_z^2, ours$statistic, tolerance = 1e-8)
    } else {
      expect_true(is.na(ours$epc) && is.na(ours$epc_z))
    }
  }))
}

test_that("classes without covariates: every scope equals the multiplier statistic", {
  skip_if_not_installed("numDeriv")
  data <- sc_data()
  fit <- sc_lca(data)
  tests <- score_tests(fit, covariates = c("g", "z"))
  expect_s3_class(tests, "latents_table")
  expect_named(tests, c("class", "covariate", "indicator", "df", "statistic", "p_value",
                        "p_adjusted", "epc", "epc_z", "flagged"))
  # Two covariates, five items, four scopes.
  expect_identical(nrow(tests), 40L)
  expect_identical(tests$p_adjusted, stats::p.adjust(tests$p_value, "BH"))
  expect_identical(tests$flagged, !is.na(tests$p_adjusted) & tests$p_adjusted < 0.05)
  expect_equal(tests$p_value, stats::pchisq(tests$statistic, tests$df, lower.tail = FALSE))
  shares <- drop(fit$profile_probabilities)
  restricted <- c(log(shares[[1L]] / shares[[2L]]), sc_class_logits(fit))
  items <- as.matrix(data[sc_items])
  design <- matrix(1, nrow(data), 1L)
  log_likelihood_of <- function(effect) {
    function(par) sc_mixture(par, design, function(rest) sc_binary_density(rest, items, effect))
  }
  expect_equal(log_likelihood_of(NULL)(restricted), fit$log_likelihood, tolerance = 1e-9)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "u2", 2L, data$g)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "u4", 4L, data$g)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "z", "u1", 1L, data$z)
})

test_that("classes with membership covariates: the multiplier statistic, and the released screen", {
  skip_if_not_installed("numDeriv")
  data <- sc_data()
  fit <- sc_lca(data, profile_covariates = c("z", "g"))
  tests <- score_tests(fit, covariates = "g")
  restricted <- c(fit$profile_coefficients[, 1L], sc_class_logits(fit))
  items <- as.matrix(data[sc_items])
  design <- cbind(1, data$z, data$g)
  log_likelihood_of <- function(effect) {
    function(par) sc_mixture(par, design, function(rest) sc_binary_density(rest, items, effect))
  }
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "u2", 2L, data$g)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "u4", 4L, data$g)
  # The effect common to the classes is the cell of the screen of 1.8.7,
  # which the default call still returns.
  screen <- as.data.frame(score_tests(fit))
  expect_named(screen, c("covariate", "indicator", "df", "statistic", "p_value", "p_adjusted",
                         "epc", "flagged"))
  expect_identical(nrow(screen), 10L)
  shared <- as.data.frame(tests)
  shared <- shared[shared$class == "shared", ]
  cells <- screen[screen$covariate == "g", ]
  # The screen is evaluated where EM stopped and the tests with `covariates`
  # at the maximum Newton steps reach from there, about 1e-5 apart.
  expect_equal(shared$statistic, cells$statistic, tolerance = 1e-3)
  expect_equal(shared$epc, cells$epc, tolerance = 1e-3)
})

test_that("the class-varying test finds an effect in one class that the shared EPC averages", {
  data <- sc_data(n = 800)
  fit <- sc_lca(data, profile_covariates = c("z", "g"))
  tests <- score_tests(fit, covariates = "g")
  items <- as.matrix(data[sc_items])
  design <- cbind(1, data$z, data$g)
  restricted <- c(fit$profile_coefficients[, 1L], sc_class_logits(fit))
  log_likelihood_of <- function(effect) {
    function(par) sc_mixture(par, design, function(rest) sc_binary_density(rest, items, effect))
  }
  # The uniform effect on u2: score against the likelihood ratio of the
  # refit, EPC against its estimate.
  uniform <- sc_refit(log_likelihood_of(c(sc_scopes$shared, list(index = 2L, values = data$g))),
                      restricted, 1L)
  ours <- sc_row(tests, "shared", "g", "u2")
  expect_true(ours$flagged)
  expect_equal(ours$statistic, uniform$ratio, tolerance = 0.15)
  expect_equal(ours$epc, uniform$estimate, tolerance = 0.2)
  # The effect on u4 in one class only: the joint test of both classes'
  # effects against the likelihood ratio with two degrees of freedom.
  separate <- sc_refit(log_likelihood_of(c(sc_scopes$varying, list(index = 4L, values = data$g))),
                       restricted, 2L)
  ours <- sc_row(tests, "varying", "g", "u4")
  expect_identical(ours$df, 2L)
  expect_equal(ours$statistic, separate$ratio, tolerance = 0.25)
  # The class the effect was drawn in is the one whose own test is larger;
  # which fitted class that is depends on the labels.
  each <- c(sc_row(tests, "profile_1", "g", "u4")$statistic,
            sc_row(tests, "profile_2", "g", "u4")$statistic)
  drawn <- which.max(abs(separate$estimate))
  expect_identical(which.max(each), drawn)
  expect_gte(ours$statistic, max(each) - 1e-8)
})

test_that("profiles: every scope equals the multiplier statistic, VVI and EEI", {
  skip_if_not_installed("numDeriv")
  data <- sc_data()
  y <- as.matrix(data[sc_scores])
  free <- sc_lpa(data)
  tests <- score_tests(free, covariates = data["g"])
  expect_identical(nrow(tests), 12L)
  shares <- drop(free$profile_probabilities)
  restricted <- c(log(shares[[1L]] / shares[[2L]]), sc_profile_parameters(free))
  design <- matrix(1, nrow(data), 1L)
  log_likelihood_of <- function(effect) {
    function(par) sc_mixture(par, design, function(rest) sc_normal_density(rest, y, effect))
  }
  expect_equal(log_likelihood_of(NULL)(restricted), free$log_likelihood, tolerance = 1e-9)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "y2", 2L, data$g,
                       fitted_variance = unname(free$variances[, 2L]))
  equal <- sc_lpa(data, model = "EEI", profile_covariates = c("z", "g"))
  tests <- score_tests(equal, covariates = c("z", "g"))
  restricted <- c(equal$profile_coefficients[, 1L], sc_profile_parameters(equal, equal = TRUE))
  design <- cbind(1, data$z, data$g)
  log_likelihood_of <- function(effect) {
    function(par) {
      sc_mixture(par, design, function(rest) sc_normal_density(rest, y, effect, equal = TRUE))
    }
  }
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "y2", 2L, data$g,
                       fitted_variance = rep(unname(equal$variances[1L, 2L]), 2L))
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "z", "y3", 3L, data$z,
                       fitted_variance = rep(unname(equal$variances[1L, 3L]), 2L))
  # EPC of the true effect against the estimate of the refit.
  refit <- sc_refit(log_likelihood_of(c(sc_scopes$shared, list(index = 2L, values = data$g))),
                    restricted, 1L)
  ours <- sc_row(tests, "shared", "g", "y2")
  expect_equal(ours$statistic, refit$ratio, tolerance = 0.15)
  expect_equal(ours$epc, refit$estimate, tolerance = 0.2)
})

test_that("transitions: the multiplier statistic of a constant and a changing covariate", {
  skip_if_not_installed("numDeriv")
  panel <- sc_panel()
  rows <- matrix(NA_integer_, 300L, 3L)
  rows[cbind(panel$id, panel$time)] <- seq_len(nrow(panel))
  chain_parameters <- function(fit) {
    move <- fit$transition_probabilities[, , 1L]
    c(stats::qlogis(fit$initial_probabilities[[1L]]), stats::qlogis(move[1L, 1L]),
      stats::qlogis(move[2L, 1L]))
  }
  binary <- paste0("u", seq_len(4))
  classes <- quietly(lta(panel, binary, id = "id", n_profiles = 2, time = "time",
                         categorical = binary, n_starts = 3, seed = 1, tol = 1e-12))
  tests <- score_tests(classes, covariates = c("g", "w"))
  expect_identical(nrow(tests), 32L)
  restricted <- c(chain_parameters(classes), sc_class_logits(classes))
  items <- as.matrix(panel[binary])
  log_likelihood_of <- function(effect) {
    function(par) sc_chain(par, rows, function(rest) sc_binary_density(rest, items, effect))
  }
  expect_equal(log_likelihood_of(NULL)(restricted), classes$log_likelihood, tolerance = 1e-9)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "u2", 2L, panel$g)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "w", "u3", 3L, panel$w)
  refit <- sc_refit(log_likelihood_of(c(sc_scopes$shared, list(index = 2L, values = panel$g))),
                    restricted, 1L)
  ours <- sc_row(tests, "shared", "g", "u2")
  expect_true(ours$flagged)
  expect_equal(ours$statistic, refit$ratio, tolerance = 0.15)
  expect_equal(ours$epc, refit$estimate, tolerance = 0.2)
  # The rows of the data in another order: the same tests.
  ordered <- panel[order(panel$id, panel$time), ]
  again <- quietly(lta(ordered, binary, id = "id", n_profiles = 2, time = "time",
                       categorical = binary, n_starts = 3, seed = 1, tol = 1e-12))
  expect_equal(sc_row(score_tests(again, covariates = "g"), "shared", "g", "u2")$statistic,
               ours$statistic, tolerance = 1e-5)
  traits <- c("y1", "y2")
  profiles <- quietly(lta(panel, traits, id = "id", n_profiles = 2, time = "time",
                          n_starts = 3, seed = 1, tol = 1e-12))
  tests <- score_tests(profiles, covariates = "g")
  restricted <- c(chain_parameters(profiles), sc_profile_parameters(profiles))
  y <- as.matrix(panel[traits])
  log_likelihood_of <- function(effect) {
    function(par) sc_chain(par, rows, function(rest) sc_normal_density(rest, y, effect))
  }
  expect_equal(log_likelihood_of(NULL)(restricted), profiles$log_likelihood, tolerance = 1e-9)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "y2", 2L, panel$g,
                       fitted_variance = unname(profiles$variances[, 2L]))
})

test_that("transitions with covariates or by occasion: the multiplier statistic", {
  skip_if_not_installed("numDeriv")
  panel <- sc_panel()
  rows <- matrix(NA_integer_, 300L, 3L)
  rows[cbind(panel$id, panel$time)] <- seq_len(nrow(panel))
  binary <- paste0("u", seq_len(4))
  items <- as.matrix(panel[binary])
  g_of_person <- panel$g[rows[, 1L]]
  # The initial state regressed on g: the direct effect of g on u2 is tested
  # given that regression.
  regressed <- quietly(lta(panel, binary, id = "id", n_profiles = 2, time = "time",
                           categorical = binary, n_starts = 3, seed = 1, tol = 1e-12,
                           initial_covariates = "g"))
  expect_s3_class(regressed, "multilpa_lta")
  tests <- score_tests(regressed, covariates = c("g", "w"))
  expect_identical(nrow(tests), 32L)
  restricted <- c(regressed$initial_coefficients[, 1L, 1L],
                  regressed$transition_coefficients[1L, 1L, , 1L], sc_class_logits_of(
                    regressed$measurement[[1L]]$response_probabilities[binary]))
  start_design <- cbind(1, g_of_person)
  log_likelihood_of <- function(effect) {
    function(par) {
      sc_chain_regressed(par, rows, function(rest) sc_binary_density(rest, items, effect),
                         start_design, 1L)
    }
  }
  expect_equal(log_likelihood_of(NULL)(restricted), regressed$log_likelihood, tolerance = 1e-9)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "u2", 2L, panel$g)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "w", "u3", 3L, panel$w)
  # Transitions that differ by occasion, continuous indicators.
  traits <- c("y1", "y2")
  by_occasion <- quietly(lta(panel, traits, id = "id", n_profiles = 2, time = "time",
                             n_starts = 3, seed = 1, tol = 1e-12, transitions = "occasion"))
  tests <- score_tests(by_occasion, covariates = "g")
  block <- by_occasion$measurement[[1L]]
  moves <- by_occasion$transition_coefficients
  restricted <- unname(c(by_occasion$initial_coefficients[1L, 1L, 1L],
                         moves[1L, 1L, , 1L], moves[2L, 1L, , 1L],
                         block$means[1L, traits], block$means[2L, traits],
                         log(block$variances[1L, traits]), log(block$variances[2L, traits])))
  y <- as.matrix(panel[traits])
  start_design <- matrix(1, 300L, 1L)
  log_likelihood_of <- function(effect) {
    function(par) {
      sc_chain_regressed(par, rows, function(rest) sc_normal_density(rest, y, effect),
                         start_design, 2L)
    }
  }
  expect_equal(log_likelihood_of(NULL)(restricted), by_occasion$log_likelihood,
               tolerance = 1e-9)
  sc_expect_multiplier(tests, log_likelihood_of, restricted, "g", "y2", 2L, panel$g,
                       fitted_variance = unname(block$variances[, 2L]))
})

test_that("the statistic does not depend on the covariate's unit or how it is given", {
  data <- sc_data()
  fit <- sc_lca(data)
  named <- as.data.frame(score_tests(fit, covariates = "g"))
  frame <- as.data.frame(score_tests(fit, covariates = data.frame(g = data$g)))
  expect_equal(frame, named, tolerance = 1e-12)
  as_matrix <- as.data.frame(score_tests(fit, covariates = cbind(g = data$g)))
  expect_equal(as_matrix, named, tolerance = 1e-12)
  scaled <- as.data.frame(score_tests(fit, covariates = data.frame(g = 10 * data$g)))
  expect_equal(scaled$statistic, named$statistic, tolerance = 1e-5)
  expect_equal(scaled$epc, named$epc / 10, tolerance = 1e-5)
  expect_equal(scaled$epc_z, named$epc_z, tolerance = 1e-5)
  # One covariate's rows do not depend on the others tested with it.
  both <- as.data.frame(score_tests(fit, covariates = c("z", "g"), adjust = "none"))
  expect_equal(both$statistic[both$covariate == "g"], named$statistic, tolerance = 1e-12)
  expect_identical(both$p_adjusted, both$p_value)
  expect_identical(score_tests(fit, covariates = "g", alpha = 0.5)$flagged,
                   !is.na(named$p_adjusted) & named$p_adjusted < 0.5)
})

test_that("an item of three categories has two parameters per effect", {
  data <- sc_data()
  data$v <- withr::with_seed(5, 1L + stats::rbinom(nrow(data), 2, 0.3 + 0.3 * data$u1))
  fit <- quietly(lca(data, c(sc_items, "v"), n_classes = 2, n_starts = 3, seed = 1,
                     tol = 1e-12))
  tests <- as.data.frame(score_tests(fit, covariates = "g"))
  of_v <- tests[tests$indicator == "v", ]
  expect_identical(of_v$df, c(2L, 2L, 2L, 4L))
  expect_true(all(is.na(of_v$epc)) && all(is.finite(of_v$statistic)))
})

test_that("fits and covariates outside the tests are refused by class", {
  data <- sc_data(n = 300)
  fit <- sc_lca(data)
  expect_error(score_tests(fit, covariates = "none_such"), class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = character()), class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = c("g", "g")), class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = 1:3), class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = data[1:10, "g", drop = FALSE]),
               class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = data.frame(g = replace(data$g, 1L, NA))),
               class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = data.frame(g = rep(1, nrow(data)))),
               class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = data.frame(g = as.character(data$g))),
               class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = "u1"), class = "latents_bad_argument")
  expect_error(score_tests(fit, covariates = "g", refit = TRUE), class = "latents_bad_argument")
  expect_error(score_tests(data, covariates = "g"), class = "latents_not_a_fit")
  full <- quietly(lpa(data, sc_scores, n_profiles = 2, model = "VVV", n_starts = 2, seed = 1))
  expect_error(score_tests(full, covariates = "g"), class = "latents_unsupported_fit_statistic")
  holed <- data
  holed$u1[1:5] <- NA
  incomplete <- quietly(lca(holed, sc_items, n_classes = 2, n_starts = 2, seed = 1,
                            missing = "fiml"))
  expect_error(score_tests(incomplete, covariates = "g"),
               class = "latents_unsupported_fit_statistic")
  freed <- sc_lca(data, profile_covariates = "g", direct_effects = "u2 ~ g")
  expect_error(score_tests(freed, covariates = "g"), class = "latents_unsupported_fit_statistic")
  panel <- sc_panel(n = 150)
  binary <- paste0("u", seq_len(4))
  # A transition model without `covariates` has no table; one whose
  # measurement differs by occasion is outside the tests.
  plain <- quietly(lta(panel, binary, id = "id", n_profiles = 2, time = "time",
                       categorical = binary, n_starts = 2, seed = 1))
  expect_error(score_tests(plain), class = "latents_unsupported_fit_statistic")
  by_occasion <- quietly(lta(panel, binary, id = "id", n_profiles = 2, time = "time",
                             categorical = binary, n_starts = 2, seed = 1,
                             measurement = "occasion"))
  expect_error(score_tests(by_occasion, covariates = "g"),
               class = "latents_unsupported_fit_statistic")
  expect_error(score_tests(by_occasion), class = "latents_unsupported_fit_statistic")
  short <- panel[!(panel$id <= 5 & panel$time == 3), ]
  unbalanced <- tryCatch(
    quietly(lta(short, binary, id = "id", n_profiles = 2, time = "time",
                categorical = binary, n_starts = 2, seed = 1)),
    error = function(e) NULL)
  if (!is.null(unbalanced)) {
    expect_error(score_tests(unbalanced, covariates = "g"),
                 class = "latents_unsupported_fit_statistic")
  }
})
