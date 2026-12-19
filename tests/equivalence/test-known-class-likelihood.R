# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Known classes (an observed grouping h beside the latent classes) in
# lpa() and lca(), in growth mixtures, mixture_regression(known_class = ), and
# in latent transition models, lta(known_class = ): the layers that
# test-known-class-growth-lta.R (Mplus, Latent GOLD, lcmm, LMest) does not hold.
#
#   independent   the log likelihood written here in base R from the model's
#                 definition,
#                   L = prod_i P(h_i) sum_k P(k | h_i, w_i) f(y_i | k, h_i),
#                 with P(h) the observed proportions (the multinomial term
#                 Mplus counts), evaluated at the fit's estimates; the class
#                 posteriors by Bayes' rule; for the transition model the
#                 forward recursion over the states
#   recovery      data drawn here in base R from known parameters, three seeds
#                 per model

known_independent <- "independent: known-class likelihood from the model's definition, base R"
known_recovery <- "independent: recovery of the parameters of data drawn in base R from the model"
known_growth_covers <- c("mixture_regression()", "logLik.latents_known_mixture()")
known_growth_tables <- c("mixture_regression()", "get_results.latents_known_mixture()",
                         "as.data.frame.latents_known_mixture()")

known_seeded <- function(seed, draw) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  draw()
}

# The multinomial term of the known classes: sum_h n_h log(n_h / n).
known_multinomial <- function(known) {
  counts <- as.vector(table(known))
  sum(counts * log(counts / sum(counts)))
}

# Rows-by-classes log densities and shares to the log likelihood and posteriors.
known_mixture <- function(log_density, shares) {
  joint <- log(shares) + log_density
  top <- apply(joint, 1L, max)
  row_log <- top + log(rowSums(exp(joint - top)))
  list(log_likelihood = sum(row_log), posterior = exp(joint - row_log))
}

# ---- growth mixtures: independent code ----------------------------------------

known_growth_long <- function() {
  wide <- utils::read.table(reference_data("data/known-class-growth.dat"),
                            col.names = c(sprintf("y%d", 1:5), "g", "x"))
  wide$id <- seq_len(nrow(wide))
  long <- stats::reshape(wide, direction = "long", varying = sprintf("y%d", 1:5), v.names = "y",
                         timevar = "time", times = 0:4, idvar = "id")
  long <- long[order(long$id, long$time), ]
  rownames(long) <- NULL
  long
}

# P(class 2 | h, x) of each person: logit a + d_h + g x, d_1 = 0.
known_growth_shares <- function(theta, known, x) {
  contrast <- c(0, theta[sprintf("membership.class_2..known_%d", seq_len(max(known))[-1L])])
  logit <- theta[["membership.class_2.(Intercept)"]] + contrast[known] +
    theta[["membership.class_2.x"]] * x
  cbind(1 - stats::plogis(logit), stats::plogis(logit))
}

# Latent class growth, invariance "measurement": one trajectory and one
# residual standard deviation per class, shared by the known classes; the
# occasions independent given the class.
known_lcga_reference <- function(theta, long) {
  persons <- split(long, long$id)
  log_density <- t(vapply(persons, \(rows) {
    vapply(1:2, \(class) {
      mean <- theta[[sprintf("coefficient.class_%d.(Intercept)", class)]] +
        theta[[sprintf("coefficient.class_%d.time", class)]] * rows$time
      sum(stats::dnorm(rows$y, mean, exp(theta[[sprintf("log_sigma.class_%d", class)]]), log = TRUE))
    }, numeric(1))
  }, numeric(2)))
  first <- long[!duplicated(long$id), ]
  mixture <- known_mixture(log_density, known_growth_shares(theta, first$g, first$x))
  mixture$log_likelihood <- mixture$log_likelihood + known_multinomial(first$g)
  mixture
}

# Growth mixture, invariance "variances": the growth-factor means of every
# known and latent class, one covariance matrix of the random intercept and
# slope (L L', L the Cholesky factor of coef()), a residual standard deviation
# per occasion and the effects of x shared by all.
known_gmm_reference <- function(theta, long) {
  factor <- matrix(c(exp(theta[["random.log_cholesky.shared.(Intercept):(Intercept)"]]),
                     theta[["random.cholesky.shared.time:(Intercept)"]], 0,
                     exp(theta[["random.log_cholesky.shared.time:time"]])), 2L)
  random <- tcrossprod(factor)
  sigma <- exp(theta[sprintf("log_sigma.occasion_%d", 1:5)])
  persons <- split(long, long$id)
  log_density <- t(vapply(persons, \(rows) {
    design <- cbind(1, rows$time)
    covariance <- design %*% random %*% t(design) + diag(sigma[rows$time + 1L]^2, nrow(rows))
    root <- chol(covariance)
    vapply(1:2, \(class) {
      name <- function(term) sprintf("coefficient.class_%d..known_%d:%s", class, rows$g[[1L]], term)
      mean <- theta[[name("(Intercept)")]] + theta[[name("time")]] * rows$time +
        theta[["coefficient.common.x"]] * rows$x +
        theta[["coefficient.common.time:x"]] * rows$time * rows$x
      scaled <- backsolve(root, rows$y - mean, transpose = TRUE)
      -0.5 * (nrow(rows) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
    }, numeric(1))
  }, numeric(2)))
  first <- long[!duplicated(long$id), ]
  mixture <- known_mixture(log_density, known_growth_shares(theta, first$g, first$x))
  mixture$log_likelihood <- mixture$log_likelihood + known_multinomial(first$g)
  mixture
}

expect_known_growth <- function(fit, reference, long, label, posterior_columns) {
  expect_reference(as.numeric(logLik(fit)), reference$log_likelihood,
                   reference = known_independent, covers = known_growth_covers,
                   tolerance = 1e-10, measure = "relative",
                   quantity = sprintf("log likelihood at coef(), multinomial term included, %s", label))
  first <- long[!duplicated(long$id), ]
  expect_reference(as.data.frame(get_results(fit, "fit"))$known_log_likelihood,
                   known_multinomial(first$g), reference = known_independent,
                   covers = known_growth_tables, tolerance = 1e-10, measure = "relative",
                   quantity = sprintf("multinomial term of the known classes, %s", label))
  assignments <- as.data.frame(get_results(fit, "assignments"))
  assignments <- assignments[!duplicated(assignments$id), ]
  ours <- as.matrix(assignments[match(first$id, assignments$id), posterior_columns])
  expect_reference(unname(ours), unname(reference$posterior), reference = known_independent,
                   covers = known_growth_tables, tolerance = 1e-9,
                   quantity = sprintf("class posteriors of the persons, %s", label))
}

test_that("the known-class growth likelihoods are the definition's", {
  long <- known_growth_long()
  lcga <- mixture_regression(y ~ time, long, n_classes = 2L, id = "id", class_level = "group",
                             membership = ~ x, known_class = "g", n_starts = 10L, seed = 1L,
                             tol = 1e-12, max_iter = 5000L)
  expect_known_growth(lcga, known_lcga_reference(coef(lcga), long), long,
                      "latent class growth, three known classes",
                      c("probability_class_1", "probability_class_2"))
  gmm <- mixture_regression(y ~ time + x + x:time, long, n_classes = 2L, id = "id",
                            class_level = "group", random = ~ time, random_covariance = "equal",
                            variance = "occasion", common = ~ x + x:time, membership = ~ x,
                            known_class = "g", invariance = "variances", n_starts = 10L,
                            seed = 1L, tol = 1e-12, max_iter = 5000L)
  expect_known_growth(gmm, known_gmm_reference(coef(gmm), long), long,
                      "growth mixture, trajectories of every known class",
                      c("posterior_class_1", "posterior_class_2"))
})

# ---- latent transition models: independent code -------------------------------

known_lta_covers <- c("lta()", "get_results.multilpa_known_transitions()")

# The forward and backward recursions of a first-order chain with categorical
# items, the initial and transition probabilities of the unit's known class and
# the response probabilities shared by all, read from the fit's tables.
# `long` has id, time (1..T, every unit complete), g and the items.
known_lta_reference <- function(fit, long, items, n_states) {
  responses <- as.data.frame(get_results(fit, "responses"))
  initial <- as.data.frame(get_results(fit, "initial"))
  transitions <- as.data.frame(get_results(fit, "transitions"))
  occasions <- sort(unique(long$time))
  long <- long[order(long$id, long$time), ]
  response <- function(state, item, category) {
    at <- responses$profile == state & responses$indicator == item &
      as.character(responses$category) == as.character(category)
    stopifnot("one response probability" = sum(at) == 1L)
    responses$probability[at]
  }
  # Rows-by-states probabilities of the observed items.
  emission <- vapply(seq_len(n_states), \(state) {
    Reduce(`*`, lapply(items, \(item) {
      categories <- sort(unique(long[[item]]))
      vapply(categories, \(category) response(state, item, category), numeric(1))[
        match(long[[item]], categories)]
    }))
  }, numeric(nrow(long)))
  by_known <- lapply(sort(unique(long$g)), \(h) {
    rows <- which(long$g == h)
    start <- vapply(seq_len(n_states), \(state) {
      initial$probability[as.character(initial$known_class) == as.character(h) &
                            initial$profile == state]
    }, numeric(1))
    move <- vapply(seq_len(n_states), \(to) {
      vapply(seq_len(n_states), \(from) {
        transitions$probability[as.character(transitions$known_class) == as.character(h) &
                                  transitions$from == from & transitions$to == to]
      }, numeric(1))
    }, numeric(n_states))
    at <- lapply(occasions, \(occasion) emission[rows[long$time[rows] == occasion], , drop = FALSE])
    forward <- Reduce(\(alpha, now) (alpha %*% move) * now, at[-1L],
                      accumulate = TRUE, sweep(at[[1L]], 2L, start, `*`))
    backward <- Reduce(\(now, beta) (now * beta) %*% t(move), at[-1L], accumulate = TRUE,
                       right = TRUE, matrix(1, nrow(at[[1L]]), n_states))
    likelihood <- rowSums(forward[[length(forward)]])
    list(log_likelihood = sum(log(likelihood)),
         posterior = do.call(rbind, lapply(seq_along(occasions), \(index) {
           data.frame(id = long$id[rows[long$time[rows] == occasions[[index]]]],
                      time = occasions[[index]], forward[[index]] * backward[[index]] / likelihood)
         })))
  })
  first <- long[!duplicated(long$id), ]
  posterior <- do.call(rbind, lapply(by_known, \(one) one$posterior))
  names(posterior) <- c("id", "time", sprintf("posterior_profile_%d", seq_len(n_states)))
  list(log_likelihood = sum(vapply(by_known, \(one) one$log_likelihood, numeric(1))) +
         known_multinomial(first$g),
       posterior = posterior[order(posterior$id, posterior$time), ])
}

expect_known_lta <- function(fit, long, items, n_states, label) {
  reference <- known_lta_reference(fit, long, items, n_states)
  expect_reference(as.numeric(logLik(fit)), reference$log_likelihood,
                   reference = known_independent,
                   covers = c("lta()", "logLik.multilpa_transitions()"),
                   tolerance = 1e-10, measure = "relative",
                   quantity = sprintf("log likelihood at the estimates, multinomial term included, %s", label))
  # The table of posteriors has one row per row of the data and state; the
  # data are in the order of the reference (units, then occasions).
  posteriors <- as.data.frame(get_results(fit, "posteriors"))
  ours <- vapply(sort(unique(posteriors$profile)), \(profile) {
    of_profile <- posteriors[posteriors$profile == profile, ]
    of_profile$posterior[match(seq_len(nrow(long)), of_profile$row)]
  }, numeric(nrow(long)))
  columns <- sprintf("posterior_profile_%d", seq_len(n_states))
  expect_reference(unname(ours), unname(as.matrix(reference$posterior[columns])),
                   reference = known_independent, covers = known_lta_covers, tolerance = 1e-9,
                   quantity = sprintf("state posteriors of every unit and occasion, %s", label))
}

known_transition_long <- function(wide, occasions, items) {
  long <- do.call(rbind, lapply(seq_len(occasions), \(t) {
    values <- wide[sprintf("u%d%d", t, seq_len(items))]
    names(values) <- sprintf("v%d", seq_len(items))
    data.frame(id = seq_len(nrow(wide)), time = t, g = wide$g, values)
  }))
  long[order(long$id, long$time), ]
}

test_that("the known-class transition likelihood is the forward recursion's", {
  items <- sprintf("v%d", 1:5)
  # User's Guide example 8.13: the posted file also holds the generating
  # classes; the first 11 columns are the items and the known class.
  ex813 <- utils::read.table(reference_data("data/known-class-ex8.13.dat"))[1:11]
  names(ex813) <- c(sprintf("u1%d", 1:5), sprintf("u2%d", 1:5), "g")
  long <- known_transition_long(ex813, 2L, 5L)
  fit <- lta(long, items, id = "id", n_profiles = 3L, time = "time", categorical = items,
             known_class = "g", n_starts = 20L, seed = 1L, tol = 1e-12)
  expect_known_lta(fit, long, items, 3L, "User's Guide ex8.13, two known classes")
  # Case 19: three known classes; one transition probability is zero.
  binary <- utils::read.table(reference_data("data/known-class-lta.dat"))
  names(binary) <- c(sprintf("u1%d", 1:5), sprintf("u2%d", 1:5), "g")
  long <- known_transition_long(binary, 2L, 5L)
  expect_warning(
    fit <- lta(long, items, id = "id", n_profiles = 3L, time = "time", categorical = items,
               known_class = "g", n_starts = 20L, seed = 1L, tol = 1e-12),
    class = "latents_boundary")
  expect_known_lta(fit, long, items, 3L, "three known classes, three states")
})

# ---- lpa() and lca(): independent code ----------------------------------------

known_lpa_covers <- c("logLik.multilpa_known_class()", "get_results.multilpa_known_class()",
                      "as.data.frame.multilpa_known_class()")

# Two known classes, two profiles whose shares differ between the known
# classes; two continuous and three binary indicators.
known_profile_data <- function(seed, n, shift = c(0, 0)) {
  known_seeded(seed, \() {
    g <- sample(c("a", "b"), n, replace = TRUE, prob = c(0.45, 0.55))
    profile <- 1L + stats::rbinom(n, 1L, ifelse(g == "a", 0.3, 0.7))
    data.frame(g = g, profile = profile,
               y1 = stats::rnorm(n, c(0, 3)[profile] + shift[(g == "b") + 1L], c(1, 1.2)[profile]),
               y2 = stats::rnorm(n, c(0, -2)[profile], c(0.9, 0.7)[profile]),
               u1 = stats::rbinom(n, 1L, c(0.2, 0.8)[profile]),
               u2 = stats::rbinom(n, 1L, c(0.1, 0.7)[profile]),
               u3 = stats::rbinom(n, 1L, c(0.3, 0.9)[profile]))
  })
}

# L = prod_i P(h_i) sum_k P(k | h_i) f(y_i | k, h_i), every parameter read for
# the row's own known class (the tables repeat what the known classes share).
known_profile_reference <- function(fit, data, vars, categorical) {
  shares <- as.data.frame(get_results(fit, "profile_probabilities"))
  profiles <- if (categorical) as.data.frame(get_results(fit, "responses")) else
    as.data.frame(get_results(fit, "profiles"))
  classes <- sort(unique(shares$profile))
  rows_of <- function(table, known, profile) {
    table[as.character(table$known_class) == known & table$profile == profile, , drop = FALSE]
  }
  log_density <- vapply(classes, \(profile) {
    by_known <- lapply(sort(unique(data$g)), \(known) {
      rows <- which(data$g == known)
      parameters <- rows_of(profiles, known, profile)
      terms <- vapply(vars, \(variable) {
        of_variable <- parameters[parameters$indicator == variable, , drop = FALSE]
        if (categorical) {
          log(of_variable$probability[match(as.character(data[[variable]][rows]),
                                            as.character(of_variable$category))])
        } else {
          stats::dnorm(data[[variable]][rows], of_variable$mean, sqrt(of_variable$variance), log = TRUE)
        }
      }, numeric(length(rows)))
      data.frame(row = rows, value = rowSums(terms))
    })
    stacked <- do.call(rbind, by_known)
    stacked$value[order(stacked$row)]
  }, numeric(nrow(data)))
  share <- vapply(classes, \(profile) {
    shares$probability[match(paste(data$g, profile), paste(shares$known_class, shares$profile))]
  }, numeric(nrow(data)))
  mixture <- known_mixture(log_density, share)
  mixture$log_likelihood <- mixture$log_likelihood + known_multinomial(data$g)
  mixture
}

expect_known_profiles <- function(fit, data, vars, categorical, verb, label) {
  reference <- known_profile_reference(fit, data, vars, categorical)
  expect_reference(as.numeric(logLik(fit)), reference$log_likelihood,
                   reference = known_independent, covers = c(verb, known_lpa_covers),
                   tolerance = 1e-10, measure = "relative",
                   quantity = sprintf("log likelihood at the estimates, multinomial term included, %s", label))
  posteriors <- as.data.frame(get_results(fit, "posteriors"))
  ours <- vapply(sort(unique(posteriors$profile)), \(profile) {
    of_profile <- posteriors[posteriors$profile == profile, ]
    of_profile$posterior[match(seq_len(nrow(data)), of_profile$row)]
  }, numeric(nrow(data)))
  expect_reference(unname(ours), unname(reference$posterior), reference = known_independent,
                   covers = c(verb, known_lpa_covers), tolerance = 1e-9,
                   quantity = sprintf("profile posteriors, %s", label))
}

test_that("the known-class profile and class likelihoods are the definition's", {
  # The mean of y1 differs between the known classes: invariance "none" and
  # "means" have something to find.
  data <- known_profile_data(601L, 600L, shift = c(0, 0.5))
  invisible(lapply(c("measurement", "full", "means", "none"), \(level) {
    fit <- lpa(data, c("y1", "y2"), n_profiles = 2, known_class = "g", invariance = level,
               n_starts = 6, seed = 1, tol = 1e-12)
    expect_known_profiles(fit, data, c("y1", "y2"), FALSE, "lpa()",
                          sprintf("lpa(), invariance %s", level))
  }))
  items <- c("u1", "u2", "u3")
  invisible(lapply(c("measurement", "none"), \(level) {
    fit <- lca(data, items, n_classes = 2, known_class = "g", invariance = level,
               n_starts = 6, seed = 1, tol = 1e-12)
    expect_known_profiles(fit, data, items, TRUE, "lca()", sprintf("lca(), invariance %s", level))
  }))
})

# ---- recovery -----------------------------------------------------------------

known_seeds <- c(701L, 702L, 703L)
known_recovery_note <- "Four standard errors of the estimate (latents' observed information), fixed before the run."

test_that("a latent class growth model with known classes recovers its parameters", {
  # 900 persons in three known classes, five occasions; the class shares
  # depend on the known class and on x. A trajectory intercept has a standard
  # error near 0.03, a known-class logit near 0.2.
  truth <- c("coefficient.class_1.(Intercept)" = 0, "coefficient.class_1.time" = 0.5,
             "coefficient.class_2.(Intercept)" = 3, "coefficient.class_2.time" = -0.3,
             "log_sigma.class_1" = 0, "log_sigma.class_2" = log(0.8),
             "membership.class_2.(Intercept)" = -0.3, "membership.class_2..known_2" = 0.8,
             "membership.class_2..known_3" = -0.6, "membership.class_2.x" = 0.5)
  invisible(lapply(known_seeds, \(seed) {
    long <- known_seeded(seed, \() {
      n <- 900L
      g <- sample(1:3, n, replace = TRUE)
      x <- stats::rnorm(n)
      class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.3 + c(0, 0.8, -0.6)[g] + 0.5 * x))
      long <- data.frame(id = rep(seq_len(n), each = 5L), time = rep(0:4, n))
      long$g <- g[long$id]
      long$x <- x[long$id]
      long$y <- c(0, 3)[class][long$id] + c(0.5, -0.3)[class][long$id] * long$time +
        stats::rnorm(nrow(long), 0, c(1, 0.8)[class][long$id])
      long
    })
    fit <- mixture_regression(y ~ time, long, n_classes = 2L, id = "id", class_level = "group",
                              membership = ~ x, known_class = "g", n_starts = 6L, seed = 1L)
    estimates <- coef(fit)
    errors <- stats::setNames(sqrt(diag(vcov(fit))), names(estimates))
    # The generating class 1 has the lower intercept; exchanged labels turn
    # the membership logits (class 2 against class 1) around.
    swap <- estimates[["coefficient.class_1.(Intercept)"]] > estimates[["coefficient.class_2.(Intercept)"]]
    exchanged <- gsub("class_1", "class_#", names(truth), fixed = TRUE)
    exchanged <- gsub("class_2", "class_1", exchanged, fixed = TRUE)
    exchanged <- gsub("class_#", "class_2", exchanged, fixed = TRUE)
    membership <- grepl("^membership", names(truth))
    fitted <- if (swap) ifelse(membership, names(truth), exchanged) else names(truth)
    sign <- ifelse(swap & membership, -1, 1)
    stopifnot("every generating parameter is in coef()" = all(fitted %in% names(estimates)),
              "every compared parameter has a standard error" = all(is.finite(errors[fitted])))
    invisible(lapply(seq_along(truth), \(index) {
      expect_reference(sign[[index]] * estimates[[fitted[[index]]]], truth[[index]],
                       reference = known_recovery,
                       covers = c("mixture_regression()", "coef.latents_known_mixture()",
                                  "vcov.latents_known_mixture()"),
                       tolerance = 4 * errors[[fitted[[index]]]],
                       quantity = sprintf("known-class growth, 900 persons, %s, seed %d",
                                          names(truth)[[index]], seed),
                       note = known_recovery_note)
    }))
  }))
})

# Rows of a table of parameter_inference() against their generating values,
# each within four of its standard errors.
expect_known_rows <- function(rows, truth, covers, design, seed) {
  stopifnot("the compared rows have standard errors" = nrow(rows) > 0L &&
              all(is.finite(rows$standard_error)), "one truth a row" = nrow(rows) == length(truth))
  invisible(lapply(seq_len(nrow(rows)), \(index) {
    expect_reference(rows$estimate[[index]], truth[[index]], reference = known_recovery,
                     covers = covers, tolerance = 4 * rows$standard_error[[index]],
                     quantity = sprintf("%s, %s of %s, %s, seed %d", design, rows$parameter[[index]],
                                        rows$outcome[[index]], rows$term[[index]], seed),
                     note = known_recovery_note)
  }))
}

test_that("a latent transition model with known classes recovers its probabilities", {
  # 1500 units in two known classes, two occasions, five binary items, two
  # states; the initial and the transition probabilities differ between the
  # known classes. A response probability has a standard error near 0.015, an
  # initial or transition probability near 0.03.
  response <- rbind(c(0.85, 0.8, 0.9, 0.75, 0.85), c(0.15, 0.2, 0.1, 0.25, 0.2))
  start <- c(0.7, 0.4)                        # P(state 1 at occasion 1), by known class
  stay <- rbind(c(0.8, 0.7), c(0.6, 0.85))    # P(stay in state 1, 2), by known class
  items <- sprintf("v%d", 1:5)
  invisible(lapply(known_seeds, \(seed) {
    long <- known_seeded(seed, \() {
      n <- 1500L
      g <- sample(1:2, n, replace = TRUE)
      first <- 2L - stats::rbinom(n, 1L, start[g])
      second <- ifelse(stats::runif(n) < stay[cbind(g, first)], first, 3L - first)
      draw <- function(state, time) {
        values <- vapply(seq_along(items), \(item) {
          stats::rbinom(n, 1L, response[state, item])
        }, numeric(n))
        colnames(values) <- items
        data.frame(id = seq_len(n), time = time, g = g, values)
      }
      long <- rbind(draw(first, 1L), draw(second, 2L))
      long[order(long$id, long$time), ]
    })
    fit <- lta(long, items, id = "id", n_profiles = 2L, time = "time", categorical = items,
               known_class = "g", n_starts = 6L, seed = 1L)
    inference <- as.data.frame(parameter_inference(fit))
    measurement <- inference[inference$level == "measurement" &
                               inference$term %in% sprintf("%s:1", items), ]
    high <- measurement$estimate[measurement$outcome == "profile_1" & measurement$term == "v1:1"]
    # The generating state of the fit's profiles 1 and 2.
    state_of <- if (high > 0.5) 1:2 else 2:1
    profile <- as.integer(sub("^profile_", "", measurement$outcome))
    covers <- c("lta()", "parameter_inference.multilpa_transitions()")
    design <- "known-class transitions, 1500 units"
    expect_known_rows(measurement,
                      response[cbind(state_of[profile], match(measurement$term, sprintf("%s:1", items)))],
                      covers, design, seed)
    initial <- inference[inference$parameter == "initial_probability", ]
    known <- as.integer(sub("^g = ", "", initial$term))
    state <- state_of[as.integer(sub("^profile_", "", initial$outcome))]
    expect_known_rows(initial, ifelse(state == 1L, start[known], 1 - start[known]),
                      covers, design, seed)
    moves <- inference[inference$parameter == "transition_probability", ]
    known <- as.integer(sub("^g = ([0-9]+):.*$", "\\1", moves$term))
    from <- state_of[as.integer(sub("^.*:profile_", "", moves$term))]
    to <- state_of[as.integer(sub("^profile_", "", moves$outcome))]
    expect_known_rows(moves, ifelse(from == to, stay[cbind(known, from)], 1 - stay[cbind(known, from)]),
                      covers, design, seed)
  }))
})

test_that("a latent profile model with known classes recovers its means and variances", {
  # 1500 rows in two known classes, two profiles whose shares differ between
  # the known classes (0.3 and 0.7 of profile 2), two indicators with the
  # same variance in both profiles. A mean has a standard error near 0.04.
  means <- rbind(c(0, 0), c(3, -2))
  variances <- c(y1 = 1, y2 = 0.64)
  invisible(lapply(known_seeds, \(seed) {
    data <- known_seeded(seed, \() {
      n <- 1500L
      g <- sample(c("a", "b"), n, replace = TRUE, prob = c(0.45, 0.55))
      profile <- 1L + stats::rbinom(n, 1L, ifelse(g == "a", 0.3, 0.7))
      data.frame(g = g, y1 = stats::rnorm(n, means[profile, 1L], 1),
                 y2 = stats::rnorm(n, means[profile, 2L], 0.8))
    })
    fit <- lpa(data, c("y1", "y2"), n_profiles = 2, known_class = "g", n_starts = 6, seed = 1)
    inference <- as.data.frame(parameter_inference(fit))
    covers <- c("lpa()", "parameter_inference.multilpa_known_class()")
    design <- "known-class profiles, 1500 rows"
    of_means <- inference[inference$parameter == "mean", ]
    first <- of_means$estimate[of_means$outcome == "profile_1" & of_means$term == "y1"]
    stopifnot("one mean of y1 in profile 1" = length(first) == 1L)
    profile_of <- if (first < 1.5) 1:2 else 2:1
    profile <- profile_of[as.integer(sub("^profile_", "", of_means$outcome))]
    expect_known_rows(of_means, means[cbind(profile, match(of_means$term, c("y1", "y2")))],
                      covers, design, seed)
    of_variances <- inference[inference$parameter == "variance", ]
    expect_known_rows(of_variances, unname(variances[of_variances$term]), covers, design, seed)
  }))
})
