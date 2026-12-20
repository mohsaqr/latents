# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# simulate() for the fit families of tests/testthat/test-simulate-all.R: continuous-time transition
# models, factor mixtures of categorical indicators, structural factor mixtures, growth mixtures with
# integrated random effects, and transition models with their own profiles at each occasion.
#
# The draws are made inside the function with `nsim`, `seed` and `n` as the only arguments, so the
# evidence is statistical, as in test-simulate.R: Monte Carlo summaries of the simulated data against
# the moments the fitted model implies. The implied moments are written here in base R from the
# model's definition, with the estimates read from coef() or from the fit's result tables (closed
# forms; stats::integrate() over a factor or a random intercept), never from the functions that draw.
#
# Every summary is a mean of independent draws, so its standard error follows from the implied
# moments and the number of draws: sqrt(p (1 - p) / m) for a proportion, sqrt(s^2 / m) for a mean,
# s^2 sqrt(2 / (m - 1)) for a variance of normal draws, sqrt((s_ii s_jj + s_ij^2) / m) for a
# covariance of normal draws. Both values are divided by that standard error and the tolerance is
# four standard errors, fixed before the first run (two-sided 6e-5 per number). The seeds are fixed.

mc_reference <- paste("independent: moments implied by the fitted model, base R from coef() and the",
                      "result tables (Monte Carlo summary)")
mc_note <- paste("Seeded Monte Carlo: both values are divided by the standard error of the simulated",
                 "summary, computed from the implied moments and the number of draws, so the tolerance",
                 "is four standard errors.")
# One declared comparison of summaries with their implied values, in standard errors.
expect_monte_carlo <- function(table, covers, quantity) {
  stopifnot("a summary table has key, observed, implied and se" =
              all(c("key", "observed", "implied", "se") %in% names(table)),
            "every standard error is positive" = all(table$se > 0))
  expect_reference(stats::setNames(table$observed / table$se, table$key),
                   stats::setNames(table$implied / table$se, table$key),
                   reference = mc_reference, covers = covers, quantity = quantity, tolerance = 4,
                   measure = "absolute", note = mc_note)
}
# A proportion `observed` of `m` draws against the probability `implied`. A probability at a
# boundary has no spread: its standard error is that of one expected draw in a million.
proportion_row <- function(key, observed, implied, m) {
  data.frame(key = key, observed = observed, implied = implied,
             se = sqrt(pmax(implied * (1 - implied), 1e-6) / m))
}
quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  })
}
# The integral of g(f) over a normal density.
over_normal <- function(g, mean = 0, variance = 1) {
  spread <- sqrt(variance)
  stats::integrate(function(f) g(f) * stats::dnorm(f, mean, spread), mean - 12 * spread,
                   mean + 12 * spread, rel.tol = 1e-9, subdivisions = 400L)$value
}
seeds <- 101:103

# ---- continuous-time transition model ------------------------------------------

# p12(t) and p21(t) of a two-state chain with rates a (1 to 2) and b (2 to 1).
two_state_moves <- function(a, b, t) {
  moved <- 1 - exp(-(a + b) * t)
  c(a / (a + b) * moved, b / (a + b) * moved)
}
ct_panel <- function(n = 150L, n_obs = 5L, seed = 11L) {
  withr::with_seed(seed, {
    units <- lapply(seq_len(n), function(unit) {
      gaps <- sample(c(0.5, 1.5), n_obs - 1L, replace = TRUE)
      state <- Reduce(function(previous, gap) {
        move <- two_state_moves(0.5, 0.3, gap)[previous]
        if (stats::runif(1L) < move) 3L - previous else previous
      }, gaps, accumulate = TRUE, init = sample.int(2L, 1L, prob = c(0.6, 0.4)))
      data.frame(id = unit, time = cumsum(c(0.5, gaps)),
                 y1 = stats::rnorm(n_obs, c(0, 2.5)[state]),
                 y2 = stats::rnorm(n_obs, c(1, -1)[state]),
                 u = ifelse(stats::runif(n_obs) < c(0.2, 0.8)[state], "yes", "no"))
    })
    do.call(rbind, units)
  })
}

test_that("a continuous-time draw has the chain and the measurement of the fitted model", {
  data <- ct_panel()
  fit <- quiet(lta(data, c("y1", "y2", "u"), id = "id", time = "time", n_profiles = 2,
                   categorical = "u", time_model = "continuous", n_starts = 2, seed = 1))
  theta <- coef(fit)
  first <- 1 - stats::plogis(theta[["initial.profile_2"]])
  rates <- exp(c(theta[["log_intensity.1->2"]], theta[["log_intensity.2->1"]]))
  covers <- "simulate.multilpa_ct_lta()"
  invisible(lapply(seeds, function(seed) {
    drawn <- simulate(fit, seed = seed, n = 3000)
    start <- drawn[!duplicated(drawn$id), ]
    rows <- seq_len(nrow(drawn))[-1L]
    same <- drawn$id[rows] == drawn$id[rows - 1L]
    origin <- drawn$true_class[rows - 1L][same]
    moved <- (drawn$true_class[rows] != drawn$true_class[rows - 1L])[same]
    gap <- round((drawn$time[rows] - drawn$time[rows - 1L])[same], 8)
    expect_setequal(unique(gap), c(0.5, 1.5))
    cells <- expand.grid(state = 1:2, gap = c(0.5, 1.5))
    chain <- rbind(
      proportion_row("first state is 1", mean(start$true_class == 1L), first, nrow(start)),
      do.call(rbind, Map(function(state, length) {
        cell <- origin == state & gap == length
        proportion_row(sprintf("leaves state %d over a gap of %.1f", state, length),
                       mean(moved[cell]), two_state_moves(rates[[1L]], rates[[2L]], length)[state],
                       sum(cell))
      }, cells$state, cells$gap)))
    expect_monte_carlo(chain, covers, sprintf(
      "Monte Carlo summary: initial state and moves by origin and gap, seed %d", seed))
    items <- expand.grid(state = 1:2, item = c("y1", "y2"), stringsAsFactors = FALSE)
    measured <- do.call(rbind, Map(function(state, item) {
      values <- drawn[[item]][drawn$true_class == state]
      variance <- exp(theta[[sprintf("log_variance.profile_%d.%s", state, item)]])
      data.frame(key = sprintf(c("mean of %s in state %d", "variance of %s in state %d"), item, state),
                 observed = c(mean(values), stats::var(values)),
                 implied = c(theta[[sprintf("mean.profile_%d.%s", state, item)]], variance),
                 se = c(sqrt(variance / length(values)), variance * sqrt(2 / (length(values) - 1))))
    }, items$state, items$item))
    answered <- do.call(rbind, lapply(1:2, function(state) {
      members <- drawn$true_class == state
      proportion_row(sprintf("u is yes in state %d", state), mean(drawn$u[members] == "yes"),
                     stats::plogis(theta[[sprintf("logit.profile_%d.u.yes", state)]]), sum(members))
    }))
    expect_monte_carlo(rbind(measured, answered), covers, sprintf(
      "Monte Carlo summary: indicator means, variances and response probabilities by state, seed %d",
      seed))
  }))
})

# ---- factor mixture of categorical indicators ----------------------------------

fmc_sample <- function(n = 600L, seed = 11L) {
  withr::with_seed(seed, {
    profile <- stats::rbinom(n, 1L, 0.45) + 1L
    f <- stats::rnorm(n, 0, c(1, 1.4)[profile])
    thresholds <- rbind(c(-1.5, -1, -1.2, 1.5, 1, 1.2), c(1.5, 1, 1.2, -1.5, -1, -1.2))
    loadings <- rbind(c(1, 1.2, 0.8, 1.4, 1, 0.9), c(1, 0.7, 1.3, 0.8, 1.1, 1.2))
    values <- vapply(1:6, function(item) {
      stats::rbinom(n, 1L, stats::plogis(loadings[profile, item] * f - thresholds[profile, item]))
    }, integer(n))
    stats::setNames(as.data.frame(values), paste0("u", 1:6))
  })
}
# The estimates of a categorical factor mixture from its result tables: per profile the
# proportion, the factor's mean and variance, and per indicator the loading and the thresholds
# (a count's log intercept).
fmc_estimates <- function(fit) {
  read <- function(what) as.data.frame(fit, what = what)
  sizes <- read("profile_probabilities")
  means <- read("factor_means")
  variances <- read("factor_covariances")
  loadings <- read("loadings")
  thresholds <- read("thresholds")
  intercepts <- if ("intercepts" %in% names(get_results(fit, what = "all"))) read("intercepts")
  lapply(sizes$profile, function(k) {
    list(share = sizes$probability[sizes$profile == k], mean = means$mean[means$profile == k],
         variance = variances$covariance[variances$profile == k],
         loading = function(item) loadings$loading[loadings$profile == k & loadings$indicator == item],
         thresholds = function(item) {
           rows <- thresholds[thresholds$profile == k & thresholds$indicator == item, ]
           rows$threshold[order(rows$cut)]
         },
         intercept = function(item) {
           intercepts$intercept[intercepts$profile == k & intercepts$indicator == item]
         })
  })
}

test_that("a binary factor mixture draw has the item and pair probabilities of the fitted model", {
  data <- fmc_sample()
  fit <- quiet(fmm(data, names(data), n_profiles = 2, categorical = names(data), n_starts = 2,
                   n_screen = 6, seed = 3))
  profiles <- fmc_estimates(fit)
  items <- names(data)
  # logit P(u = 1 | f, k) = lambda_jk f - tau_jk.
  positive <- function(profile, item) {
    function(f) stats::plogis(profile$loading(item) * f - profile$thresholds(item))
  }
  item_probability <- vapply(profiles, function(profile) {
    vapply(items, function(item) over_normal(positive(profile, item), profile$mean, profile$variance),
           numeric(1))
  }, numeric(length(items)))
  pairs <- utils::combn(items, 2L)
  pair_probability <- apply(pairs, 2L, function(pair) {
    sum(vapply(profiles, function(profile) {
      profile$share * over_normal(function(f) {
        positive(profile, pair[[1L]])(f) * positive(profile, pair[[2L]])(f)
      }, profile$mean, profile$variance)
    }, numeric(1)))
  })
  covers <- "simulate.latents_fmm_categorical()"
  n <- 20000L
  invisible(lapply(seeds, function(seed) {
    drawn <- simulate(fit, seed = seed, n = n)
    expect_identical(nrow(drawn), n)
    by_profile <- do.call(rbind, lapply(seq_along(profiles), function(k) {
      members <- drawn$true_class == k
      proportion_row(sprintf("%s is 1 in profile %d", items, k),
                     vapply(items, function(item) mean(drawn[[item]][members] == 1), numeric(1)),
                     item_probability[, k], sum(members))
    }))
    expect_monte_carlo(rbind(proportion_row("profile 1", mean(drawn$true_class == 1L),
                                            profiles[[1L]]$share, n), by_profile),
                       covers, sprintf(
      "Monte Carlo summary: profile share and item probabilities by profile, binary items, seed %d",
      seed))
    both <- apply(pairs, 2L, function(pair) mean(drawn[[pair[[1L]]]] == 1 & drawn[[pair[[2L]]]] == 1))
    expect_monte_carlo(proportion_row(sprintf("%s and %s are 1", pairs[1L, ], pairs[2L, ]), both,
                                      pair_probability, n),
                       covers, sprintf(
      "Monte Carlo summary: probability that two items are both 1, binary items, seed %d", seed))
  }))
})

test_that("ordinal and count indicators of a factor mixture draw have the fitted model's moments", {
  n <- 600L
  mixed <- withr::with_seed(12, {
    profile <- stats::rbinom(n, 1L, 0.5) + 1L
    f <- stats::rnorm(n)
    ordinal <- function(loading, cuts) {
      latent <- loading * f + stats::rlogis(n)
      1L + as.integer(rowSums(latent > cuts[profile, , drop = FALSE]))
    }
    data.frame(
      o1 = ordinal(1.2, rbind(c(-1.5, 0, 1.5), c(-0.5, 1, 2.5))),
      o2 = ordinal(0.9, rbind(c(0, 1, 2), c(-2, -1, 0))),
      b1 = stats::rbinom(n, 1L, stats::plogis(f + c(-1, 1)[profile])),
      b2 = stats::rbinom(n, 1L, stats::plogis(0.8 * f + c(1, -1)[profile])),
      c1 = stats::rpois(n, exp(c(0.2, 1)[profile] + 0.4 * f)))
  })
  fit <- quiet(fmm(mixed, names(mixed), n_profiles = 2, categorical = c("b1", "b2"),
                   ordinal = c("o1", "o2"), count = "c1", ordinal_model = "cumulative", seed = 2))
  profiles <- fmc_estimates(fit)
  covers <- "simulate.latents_fmm_categorical()"
  invisible(lapply(seeds, function(seed) {
    drawn <- simulate(fit, seed = seed, n = 20000)
    rows <- do.call(rbind, lapply(seq_along(profiles), function(k) {
      profile <- profiles[[k]]
      members <- drawn$true_class == k
      m <- sum(members)
      # A Poisson count with a normal log mean: the lognormal mean and variance.
      lambda <- profile$loading("c1")
      location <- profile$intercept("c1") + lambda * profile$mean
      spread <- lambda^2 * profile$variance
      mean_count <- exp(location + spread / 2)
      variance_count <- mean_count + (exp(spread) - 1) * exp(2 * location + spread)
      # Cumulative logit: P(u = c | f) = plogis(lambda f - tau_(c-1)) - plogis(lambda f - tau_c).
      ordinal <- do.call(rbind, lapply(c("o1", "o2"), function(item) {
        cuts <- c(-Inf, profile$thresholds(item), Inf)
        implied <- vapply(seq_len(length(cuts) - 1L), function(category) {
          over_normal(function(f) {
            stats::plogis(profile$loading(item) * f - cuts[category]) -
              stats::plogis(profile$loading(item) * f - cuts[category + 1L])
          }, profile$mean, profile$variance)
        }, numeric(1))
        proportion_row(sprintf("%s is %d in profile %d", item, seq_along(implied), k),
                       vapply(seq_along(implied), function(category) {
                         mean(drawn[[item]][members] == category)
                       }, numeric(1)), implied, m)
      }))
      binary <- do.call(rbind, lapply(c("b1", "b2"), function(item) {
        proportion_row(sprintf("%s is 1 in profile %d", item, k), mean(drawn[[item]][members] == 1),
                       over_normal(function(f) {
                         stats::plogis(profile$loading(item) * f - profile$thresholds(item))
                       }, profile$mean, profile$variance), m)
      }))
      rbind(data.frame(key = sprintf("mean of c1 in profile %d", k),
                       observed = mean(drawn$c1[members]), implied = mean_count,
                       se = sqrt(variance_count / m)), ordinal, binary)
    }))
    expect_monte_carlo(rows, covers, sprintf(
      "Monte Carlo summary: count mean and category probabilities by profile, mixed items, seed %d",
      seed))
  }))
})

# ---- structural factor mixture -------------------------------------------------

test_that("a structural factor mixture draw has the reduced-form moments of the fitted model", {
  n <- 400L
  data <- withr::with_seed(11, {
    x <- stats::rnorm(n)
    w <- stats::rnorm(n)
    high <- stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.9 * x))
    f <- 2.4 * high + 0.5 * w + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9, 0.6)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    y[, 3L] <- y[, 3L] + 0.4 * w
    stats::setNames(data.frame(y, x = x, w = w), c(paste0("y", 1:5), "x", "w"))
  })
  vars <- paste0("y", 1:5)
  fit <- quiet(fmm(data, vars, n_profiles = 2, intercepts = "equal", profile_covariates = "x",
                   factor_regressions = "factor_1 ~ w", direct_effects = "y3 ~ w", n_starts = 6,
                   seed = 1))
  read <- function(what) as.data.frame(fit, what = what)
  of <- function(table, k, value) {
    rows <- table[table$profile == k, ]
    rows[[value]][match(vars, rows$indicator)]
  }
  # One factor: y = nu + lambda eta + kappa w + e, eta = alpha_k + gamma w + zeta. Given w and the
  # profile, y has mean nu + lambda alpha_k + (lambda gamma + kappa) w and covariance
  # psi lambda lambda' + diag(theta).
  reduced <- lapply(1:2, function(k) {
    lambda <- of(read("loadings"), k, "loading")
    direct <- read("direct_effects")
    direct <- direct[direct$profile == k, ]
    kappa <- replace(numeric(length(vars)), match(direct$indicator, vars), direct$estimate)
    means <- read("factor_means")
    psi <- read("factor_covariances")
    gamma <- read("factor_regressions")
    list(mu = of(read("intercepts"), k, "intercept") + lambda * means$mean[means$profile == k],
         slopes = lambda * gamma$estimate[gamma$profile == k] + kappa,
         sigma = psi$covariance[psi$profile == k] * tcrossprod(lambda) +
           diag(of(read("unique_variances"), k, "unique_variance")))
  })
  # Membership: P(profile 1 | x) = plogis(a + b x), the second profile the reference.
  logits <- read("coefficients")
  logits <- logits[logits$parameter == "logit" & logits$outcome == "profile_1", ]
  logit_of <- function(term) logits$estimate[logits$term == term]
  covers <- "simulate.latents_fmm_structural()"
  draws <- 20000L
  cells <- which(lower.tri(diag(length(vars)), diag = TRUE), arr.ind = TRUE)
  invisible(lapply(seeds, function(seed) {
    drawn <- simulate(fit, seed = seed, n = draws)
    share <- stats::plogis(logit_of("(Intercept)") + logit_of("x") * drawn$x)
    rows <- do.call(rbind, lapply(1:2, function(k) {
      members <- drawn$true_class == k
      m <- sum(members)
      part <- reduced[[k]]
      # The part of y the covariate does not carry, and its residual about the mean.
      level <- as.matrix(drawn[members, vars]) - outer(drawn$w[members], part$slopes)
      residual <- sweep(level, 2L, part$mu)
      covariance <- crossprod(residual) / m
      variances <- diag(part$sigma)
      rbind(data.frame(key = sprintf("mean of %s less its slope on w, profile %d", vars, k),
                       observed = unname(colMeans(level)), implied = part$mu,
                       se = sqrt(variances / m)),
            data.frame(key = sprintf("covariance of %s and %s given w, profile %d",
                                     vars[cells[, "row"]], vars[cells[, "col"]], k),
                       observed = covariance[cells], implied = part$sigma[cells],
                       se = sqrt((variances[cells[, "row"]] * variances[cells[, "col"]] +
                                    part$sigma[cells]^2) / m)))
    }))
    membership <- data.frame(key = "profile 1", observed = mean(drawn$true_class == 1L),
                             implied = mean(share), se = sqrt(mean(share * (1 - share)) / draws))
    expect_monte_carlo(rbind(membership, rows), covers, sprintf(
      "Monte Carlo summary: membership, means and covariances by profile given the covariates, seed %d",
      seed))
  }))
})

# ---- growth mixture with integrated random effects -----------------------------

growth_data <- function(family, n = 150L, seed = 3L) {
  withr::with_seed(seed, {
    times <- 0:3
    class <- sample(1:2, n, replace = TRUE)
    intercept <- stats::rnorm(n, 0, 0.8)
    out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
    eta <- c(-1, 1)[class][out$id] + c(0.6, -0.4)[class][out$id] * out$time + intercept[out$id]
    out$y <- switch(family,
      binomial = stats::rbinom(nrow(out), 1L, stats::plogis(eta)),
      poisson = stats::rpois(nrow(out), exp(eta)))
    out
  })
}
growth_fit <- function(data, family) {
  quiet(mixture_regression(y ~ time, data = data, n_classes = 2, family = family, id = "id",
                           class_level = "group", random = "intercept", n_starts = 2, seed = 1))
}
# The classes' shares, intercepts, slopes and random-intercept standard deviations, from the tables.
growth_estimates <- function(fit) {
  fixed <- as.data.frame(fit, what = "coefficients")
  shares <- as.data.frame(fit, what = "classes")
  random <- as.data.frame(fit, what = "random")
  random <- random[random$parameter == "SD", ]
  classes <- shares$class
  term <- function(name) fixed$estimate[match(paste(classes, name), paste(fixed$class, fixed$term))]
  data.frame(share = shares$share, intercept = term("(Intercept)"), slope = term("time"),
             spread = random$estimate[match(classes, random$class)])
}

test_that("a binary growth mixture draw has the fitted model's response probabilities", {
  data <- growth_data("binomial")
  fit <- growth_fit(data, "binomial")
  p <- growth_estimates(fit)
  response <- function(k, t, u) stats::plogis(p$intercept[k] + p$slope[k] * t + p$spread[k] * u)
  times <- 0:3
  at_time <- vapply(times, function(t) {
    sum(vapply(1:2, function(k) p$share[k] * over_normal(function(u) response(k, t, u)), numeric(1)))
  }, numeric(1))
  # A one at both of the first two occasions: the intercept is the person's.
  both <- sum(vapply(1:2, function(k) {
    p$share[k] * over_normal(function(u) response(k, 0, u) * response(k, 1, u))
  }, numeric(1)))
  invisible(lapply(seeds, function(seed) {
    values <- as.matrix(simulate(fit, nsim = 200, seed = seed))
    expect_identical(nrow(values), nrow(data))
    joint <- values[data$time == 0, ] * values[data$time == 1, ]
    rows <- rbind(
      proportion_row(sprintf("y is 1 at time %d", times),
                     vapply(times, function(t) mean(values[data$time == t, ]), numeric(1)), at_time,
                     sum(data$time == 0) * ncol(values)),
      proportion_row("y is 1 at times 0 and 1", mean(joint), both, length(joint)))
    expect_monte_carlo(rows, "simulate.latents_growth_integrated()", sprintf(
      "Monte Carlo summary: response probability at each time and at two times, binary, seed %d",
      seed))
  }))
})

test_that("a Poisson growth mixture draw has the fitted model's lognormal means", {
  data <- growth_data("poisson")
  fit <- growth_fit(data, "poisson")
  p <- growth_estimates(fit)
  times <- 0:3
  invisible(lapply(seeds, function(seed) {
    values <- as.matrix(simulate(fit, nsim = 200, seed = seed))
    expect_identical(nrow(values), nrow(data))
    rows <- do.call(rbind, lapply(times, function(t) {
      # A Poisson count whose log mean is normal: mean exp(m + s^2 / 2) in each class, and
      # E[y^2] = E[y] + E[y]^2 exp(s^2).
      class_mean <- exp(p$intercept + p$slope * t + p$spread^2 / 2)
      implied <- sum(p$share * class_mean)
      square <- sum(p$share * (class_mean + class_mean^2 * exp(p$spread^2)))
      observed <- values[data$time == t, ]
      data.frame(key = sprintf("mean of y at time %d", t), observed = mean(observed),
                 implied = implied, se = sqrt((square - implied^2) / length(observed)))
    }))
    expect_monte_carlo(rows, "simulate.latents_growth_integrated()", sprintf(
      "Monte Carlo summary: mean count at each time, Poisson, seed %d", seed))
  }))
})

# ---- transition model with its own profiles at each occasion --------------------

# Designs a (two continuous indicators, profiles 2, 3, 2, n = 600) and c (five binary
# indicators, profiles 2, 3, n = 1500) of test-lta-occasion-profiles.R, whose estimates agree
# with Latent GOLD and Mplus there. coef() names the parameters `mean.occasion_t.profile_k.<item>`,
# `variance.occasion_t.profile_k.<item>`, `response.occasion_t.profile_k.<item>.<level>`,
# `initial.profile_k` and `transition.occasion_t.profile_k.to_profile_l`.
occasion_long <- function(design, stub, n_occasions, n_items) {
  wide <- utils::read.table(reference_data(file.path("data", "occasion-profiles",
                                                     paste0(design, ".dat"))), na.strings = "-99")
  do.call(rbind, lapply(seq_len(n_occasions), function(t) {
    stats::setNames(data.frame(seq_len(nrow(wide)), t, wide[(t - 1L) * n_items + seq_len(n_items)]),
                    c("id", "time", paste0(stub, seq_len(n_items))))
  }))
}
# The chain of a draw against the fitted one: the first profile, and every move by its origin.
occasion_chain <- function(drawn, theta, sizes) {
  get <- function(...) {
    name <- sprintf(...)
    stopifnot("coef() names the parameter" = all(name %in% names(theta)))
    unname(theta[name])
  }
  states <- vapply(seq_along(sizes), function(t) {
    rows <- drawn[drawn$time == t, ]
    as.integer(rows$true_class[order(rows$id)])
  }, integer(length(unique(drawn$id))))
  first <- proportion_row(sprintf("profile %d at occasion 1", seq_len(sizes[[1L]])),
                          tabulate(states[, 1L], sizes[[1L]]) / nrow(states),
                          get("initial.profile_%d", seq_len(sizes[[1L]])), nrow(states))
  moves <- do.call(rbind, lapply(seq_along(sizes)[-1L], function(t) {
    cells <- expand.grid(to = seq_len(sizes[[t]]), from = seq_len(sizes[[t - 1L]]))
    do.call(rbind, Map(function(from, to) {
      origin <- states[, t - 1L] == from
      proportion_row(sprintf("occasion %d: profile %d to profile %d", t - 1L, from, to),
                     mean(states[origin, t] == to),
                     get("transition.occasion_%d.profile_%d.to_profile_%d", t - 1L, from, to),
                     sum(origin))
    }, cells$from, cells$to))
  }))
  rbind(first, moves)
}

test_that("a draw of a model with its own profiles at each occasion has the fitted chain and measurement", {
  covers <- "simulate.latents_occasion_profiles()"
  panel <- occasion_long("a", "y", 3L, 2L)
  sizes <- c(2L, 3L, 2L)
  fit <- lta(panel, c("y1", "y2"), id = "id", time = "time", n_profiles = sizes, seed = 1)
  theta <- coef(fit)
  invisible(lapply(seeds, function(seed) {
    drawn <- simulate(fit, n = 4000, seed = seed)
    expect_monte_carlo(occasion_chain(drawn, theta, sizes), covers, sprintf(
      "Monte Carlo summary: initial profile and moves by origin, continuous indicators, seed %d", seed))
    cells <- do.call(rbind, lapply(seq_along(sizes), function(t) {
      expand.grid(occasion = t, profile = seq_len(sizes[[t]]), item = c("y1", "y2"),
                  stringsAsFactors = FALSE)
    }))
    measured <- do.call(rbind, Map(function(t, k, item) {
      values <- drawn[[item]][drawn$time == t & drawn$true_class == k]
      variance <- theta[[sprintf("variance.occasion_%d.profile_%d.%s", t, k, item)]]
      data.frame(key = sprintf(c("mean of %s, occasion %d, profile %d",
                                 "variance of %s, occasion %d, profile %d"), item, t, k),
                 observed = c(mean(values), stats::var(values)),
                 implied = c(theta[[sprintf("mean.occasion_%d.profile_%d.%s", t, k, item)]], variance),
                 se = c(sqrt(variance / length(values)), variance * sqrt(2 / (length(values) - 1))))
    }, cells$occasion, cells$profile, cells$item))
    expect_monte_carlo(measured, covers, sprintf(
      "Monte Carlo summary: indicator means and variances by occasion and profile, seed %d", seed))
  }))

  items <- paste0("u", 1:5)
  binary <- occasion_long("c", "u", 2L, 5L)
  binary_sizes <- c(2L, 3L)
  binary_fit <- lta(binary, items, id = "id", time = "time", n_profiles = binary_sizes, seed = 1,
                    categorical = items)
  binary_theta <- coef(binary_fit)
  invisible(lapply(seeds, function(seed) {
    drawn <- simulate(binary_fit, n = 4000, seed = seed)
    expect_monte_carlo(occasion_chain(drawn, binary_theta, binary_sizes), covers, sprintf(
      "Monte Carlo summary: initial profile and moves by origin, binary indicators, seed %d", seed))
    cells <- do.call(rbind, lapply(seq_along(binary_sizes), function(t) {
      expand.grid(occasion = t, profile = seq_len(binary_sizes[[t]]), item = items,
                  stringsAsFactors = FALSE)
    }))
    answered <- do.call(rbind, Map(function(t, k, item) {
      members <- drawn$time == t & drawn$true_class == k
      proportion_row(sprintf("%s is 1, occasion %d, profile %d", item, t, k),
                     mean(as.character(drawn[[item]][members]) == "1"),
                     binary_theta[[sprintf("response.occasion_%d.profile_%d.%s.1", t, k, item)]],
                     sum(members))
    }, cells$occasion, cells$profile, cells$item))
    expect_monte_carlo(answered, covers, sprintf(
      "Monte Carlo summary: response probabilities by occasion and profile, seed %d", seed))
  }))
})
