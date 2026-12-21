# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The former Mplus AUXILIARY settings (E), (R) and (DCAT) against the
# simulation results Mplus's authors published for them (ledger row STEP-04):
# Asparouhov and Muthen (2014), "Auxiliary variables in mixture modeling:
# three-step approaches using Mplus", Mplus Web Note 15 version 8, Tables 2
# (latent class predictor, pseudo-class column), 6 (distal outcome,
# pseudo-class column) and 8 (categorical distal outcome, Lanza's method).
# Mplus 9.1.1 no longer runs these settings, so its published results are
# the Mplus reference left. Each design is repeated here with fewer
# replications than the note's, one cell of Table 2 excepted (the full designs: kit
# equivalence/step-three-auxiliary/simulate.R, results in its README).
#
# Tolerances, fixed before the runs, are the note's rounding (0.005) plus
# three Monte Carlo standard errors of the difference of the two studies:
#   bias      0.005 + 3 sd sqrt(1/R + 1/R_note), sd the standard deviation
#             of the estimate over these replications;
#   coverage  0.005 + 3 sqrt(p (1 - p) (1/R + 1/R_note)), p the note's.
# The note prints absolute bias.

tolerance_bias <- function(sd, replications, published) {
  0.005 + 3 * sd * sqrt(1 / replications + 1 / published)
}
tolerance_coverage <- function(p, replications, published) {
  0.005 + 3 * sqrt(p * (1 - p) * (1 / replications + 1 / published))
}
# The two-class design of the note's sections 3.1 and 6.1: five binary
# items, P(U = 1 | C) = 1 / (1 + exp(tau_c)), tau_2 = -tau_1, classes of 43%
# and 57%; a normal distal outcome with means 0 and 0.7, or a standard normal
# predictor with P(C = 1 | X) = 1 / (1 + exp(0.3 + 0.5 X)).
#
# Which class has the mean 0.7: the note's text gives it to "class 2" and
# lists the sizes as "43% and 57%", but its Table 6 is that of the 43% class.
# The pseudo-class mean of a class converges to 0.7 P(true class | drawn
# class), which the design gives exactly (sum over the six sum scores): a
# bias of -0.099, -0.154, -0.224 at tau = 1.25, 1, 0.75 when the class is
# the 43% one, and -0.075, -0.116, -0.169 when it is the 57% one. The note
# prints .10, .16 (.15 at N = 2000), .22. (Mplus's [c#1*0.3] makes its class
# 1 the 57% class.) So the mean 0.7 goes to the 43% class here. The
# entropies the note states (0.7, 0.6, 0.5) label its rows; the design's are
# 0.70, 0.56 and 0.38.
two_class <- function(n, tau, seed, predictor = FALSE) {
  set.seed(seed)
  x <- stats::rnorm(n)
  class <- 2L - (stats::runif(n) < if (predictor) 1 / (1 + exp(0.3 + 0.5 * x)) else 0.43)
  p <- 1 / (1 + exp(c(tau, -tau)[class]))
  items <- vapply(seq_len(5L), function(item) as.integer(stats::runif(n) < p), integer(n))
  colnames(items) <- paste0("u", seq_len(5L))
  data.frame(items, y = stats::rnorm(n, c(0.7, 0)[class]), x = x)
}
fit_two <- function(data) {
  suppressWarnings(suppressMessages(
    lca(data, paste0("u", seq_len(5L)), n_classes = 2, n_starts = 5, seed = 1)))
}
# The design's class 2 (57%) has the larger P(u1 = 1), its class 1 (43%, the
# class of the distal mean 0.7) the smaller.
second_class <- function(fit) which.max(fit$response_probabilities[[1L]][, "1"])
small_class <- function(fit) which.min(fit$response_probabilities[[1L]][, "1"])
summarise <- function(rows, truth) {
  rows <- do.call(rbind, rows)
  list(bias = abs(mean(rows[, "estimate"]) - truth), sd = stats::sd(rows[, "estimate"]),
       coverage = mean(rows[, "low"] <= truth & truth <= rows[, "high"]))
}
taus <- c(1.25, 1, 0.75)
entropies <- c("0.7", "0.6", "0.5")
replications <- 150L

test_that("pseudo-class distal means have the bias and coverage of Mplus's (E), Web Note 15 Table 6", {
  published <- data.frame(entropy = entropies, bias = c(0.10, 0.16, 0.22),
                          coverage = c(0.76, 0.50, 0.24))
  results <- lapply(seq_along(taus), function(cell) {
    summarise(lapply(seq_len(replications), function(replication) {
      seed <- 610000L + 1000L * cell + replication
      data <- two_class(500L, taus[[cell]], seed)
      fit <- fit_two(data)
      set.seed(seed)
      table <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class", draws = 20))
      at <- small_class(fit)
      c(estimate = table$estimate[at], low = table$conf_low[at], high = table$conf_high[at])
    }), 0.7)
  })
  for (cell in seq_along(taus)) {
    expect_reference(results[[cell]]$bias, published$bias[[cell]],
                     reference = "published: Asparouhov & Muthen (2014), Mplus Web Note 15, Table 6 (PC)",
                     covers = "three_step()", key = paste0("entropy_", entropies[[cell]]),
                     quantity = sprintf("absolute bias of the class mean 0.7 (the 43%% class), pseudo-class draws, N = 500, entropy %s", entropies[[cell]]),
                     tolerance = tolerance_bias(results[[cell]]$sd, replications, 500L),
                     measure = "absolute",
                     note = sprintf("%d replications here, 500 in the note; 20 draws in both.", replications))
    expect_reference(results[[cell]]$coverage, published$coverage[[cell]],
                     reference = "published: Asparouhov & Muthen (2014), Mplus Web Note 15, Table 6 (PC)",
                     covers = "three_step()", key = paste0("entropy_", entropies[[cell]]),
                     quantity = sprintf("coverage of the 95%% interval of the class mean 0.7 (the 43%% class), pseudo-class draws, N = 500, entropy %s", entropies[[cell]]),
                     tolerance = tolerance_coverage(published$coverage[[cell]], replications, 500L),
                     measure = "absolute")
  }
})

# Table 2 (R): r3step(draws = 20). The cell at entropy 0.5 is repeated 500
# times, as in the note; the other two 150 times, as the rest of this file.
# At 150 its coverage was 0.367 against the note's 0.24, 0.003 outside this
# file's rule (mini-ci run 20261220-235724). 800 replications of the kit's
# simulation with other seeds (equivalence/step-three-auxiliary/simulate.R,
# mini-ci run 20261221-202632-latents-p3-cmpb) gave bias 0.280 and mean
# squared error 0.083, the note's .28 and .083, and coverage 0.284 (0.274
# with the normal quantile in place of the t quantile of Rubin's rules): 1.8
# standard errors of the difference of two simulation studies from 0.24. So
# 150 replications could not tell chance from a difference, and the cell has
# the note's number of them. The number was set before this block was run
# with it; the rule of the tolerance is unchanged. With 500 the coverage is
# 0.294, 0.054 from the note's against a tolerance of 0.086 (mini-ci run
# 20261221-204946-latents-p3-cmpb).
replications_predictor <- c(150L, 150L, 500L)

test_that("the pseudo-class membership regression has the bias and coverage of Mplus's (R), Web Note 15 Table 2", {
  published <- data.frame(entropy = entropies, bias = c(0.13, 0.20, 0.28),
                          coverage = c(0.84, 0.59, 0.24))
  results <- lapply(seq_along(taus), function(cell) {
    summarise(lapply(seq_len(replications_predictor[[cell]]), function(replication) {
      seed <- 210000L + 1000L * cell + replication
      data <- two_class(500L, taus[[cell]], seed, predictor = TRUE)
      fit <- fit_two(data)
      set.seed(seed)
      table <- as.data.frame(r3step(fit, data, "x", draws = 20))
      slope <- table[table$term == "x", , drop = FALSE]
      # The table has the logit of class 1 against class 2; the design's
      # slope is that of its class 2 against its class 1.
      sign <- if (second_class(fit) == 2L) -1 else 1
      bounds <- sort(sign * c(slope$conf_low, slope$conf_high))
      c(estimate = sign * slope$estimate, low = bounds[[1L]], high = bounds[[2L]])
    }), 0.5)
  })
  for (cell in seq_along(taus)) {
    expect_reference(results[[cell]]$bias, published$bias[[cell]],
                     reference = "published: Asparouhov & Muthen (2014), Mplus Web Note 15, Table 2 (PC)",
                     covers = "r3step()", key = paste0("entropy_", entropies[[cell]]),
                     quantity = sprintf("absolute bias of the slope of class on the predictor, pseudo-class draws, N = 500, entropy %s", entropies[[cell]]),
                     tolerance = tolerance_bias(results[[cell]]$sd, replications_predictor[[cell]], 500L),
                     measure = "absolute",
                     note = sprintf("%d replications here, 500 in the note; 20 draws in both.",
                                    replications_predictor[[cell]]))
    expect_reference(results[[cell]]$coverage, published$coverage[[cell]],
                     reference = "published: Asparouhov & Muthen (2014), Mplus Web Note 15, Table 2 (PC)",
                     covers = "r3step()", key = paste0("entropy_", entropies[[cell]]),
                     quantity = sprintf("coverage of the 95%% interval of the slope, pseudo-class draws, N = 500, entropy %s", entropies[[cell]]),
                     tolerance = tolerance_coverage(published$coverage[[cell]],
                                                    replications_predictor[[cell]], 500L),
                     measure = "absolute")
  }
})

test_that("DCAT has the bias and coverage of Mplus's, Web Note 15 Table 8", {
  # Three classes of 32%, 44% and 24%, ten binary items with P(U = 0 | C = 1)
  # = 1 / (1 + exp(tau)), class 3 the reverse, class 2 as class 1 on items
  # 1-5 and as class 3 on items 6-10; a six-category outcome. The row of the
  # table repeated: N = 2000, tau = 1 (entropy 0.65), P(X = 2 | class).
  sizes <- c(0.32, 0.44, 0.24)
  shares <- rbind(c(0.18, 0.09, 0.23, 0.23, 0.09, 0.18), c(0.08, 0.65, 0.05, 0.03, 0.11, 0.08),
                  c(0.07, 0.11, 0.32, 0.23, 0.09, 0.18))
  zero <- 1 / (1 + exp(1))
  p_one <- rbind(rep(1 - zero, 10L), c(rep(1 - zero, 5L), rep(zero, 5L)), rep(zero, 10L))
  items <- paste0("u", seq_len(10L))
  orders <- list(1:3, c(1L, 3L, 2L), c(2L, 1L, 3L), c(2L, 3L, 1L), c(3L, 1L, 2L), 3:1)
  n <- 2000L
  dcat_replications <- 40L
  rows <- lapply(seq_len(dcat_replications), function(replication) {
    set.seed(810000L + replication)
    class <- findInterval(stats::runif(n), cumsum(sizes)[-3L]) + 1L
    data <- as.data.frame(vapply(seq_len(10L), function(item) {
      as.integer(stats::runif(n) < p_one[class, item])
    }, integer(n)))
    names(data) <- items
    x <- 1L + rowSums(stats::runif(n) > t(apply(shares, 1L, cumsum))[class, -6L, drop = FALSE])
    data$x <- factor(x)
    data[paste0("d", 2:6)] <- lapply(2:6, function(category) as.integer(x == category))
    fit <- suppressWarnings(suppressMessages(
      lca(data, items, n_classes = 3, n_starts = 10, seed = 1, tol = 1e-10,
          profile_covariates = paste0("d", 2:6))))
    table <- as.data.frame(three_step(fit, data, "x", method = "lanza"))
    estimated <- vapply(fit$response_probabilities[items], function(block) block[, "1"], numeric(3L))
    order <- orders[[which.min(vapply(orders, function(order) {
      sum((estimated[order, ] - p_one)^2)
    }, numeric(1)))]]
    second <- table[table$category == "2", , drop = FALSE]
    second <- second[match(order, second$class), , drop = FALSE]
    cbind(estimate = second$estimate, low = second$conf_low, high = second$conf_high)
  })
  published <- data.frame(class = 1:3, bias = c(0, 0, 0), coverage = c(0.93, 0.95, 0.95))
  for (class in 1:3) {
    result <- summarise(lapply(rows, function(row) row[class, , drop = FALSE]), shares[class, 2L])
    expect_reference(result$bias, published$bias[[class]],
                     reference = "published: Asparouhov & Muthen (2014), Mplus Web Note 15, Table 8 (Lanza, DCAT)",
                     covers = "three_step()", key = paste0("class_", class),
                     quantity = sprintf("absolute bias of P(X = 2 | class %d), DCAT, N = 2000, entropy 0.65", class),
                     tolerance = tolerance_bias(result$sd, dcat_replications, 100L),
                     measure = "absolute",
                     note = sprintf("%d replications here, 100 in the note.", dcat_replications))
    expect_reference(result$coverage, published$coverage[[class]],
                     reference = "published: Asparouhov & Muthen (2014), Mplus Web Note 15, Table 8 (Lanza, DCAT)",
                     covers = "three_step()", key = paste0("class_", class),
                     quantity = sprintf("coverage of the 95%% interval of P(X = 2 | class %d), DCAT, N = 2000, entropy 0.65", class),
                     tolerance = tolerance_coverage(published$coverage[[class]], dcat_replications, 100L),
                     measure = "absolute",
                     note = "latents' interval is on the logit scale.")
  }
})
