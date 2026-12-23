# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Mplus User's Guide examples 10.8, 10.9 and 10.10 (ledger row GRO-16):
# two-level growth mixtures, occasions within persons within clusters, on the
# posted data (data/mplus-ug-ex10.8.dat, 2000 persons in 100 clusters;
# data/mplus-ug-ex10.9.dat, 1000 persons in 110 clusters;
# data/mplus-ug-ex10.10.dat, 2000 persons in 100 clusters).
#
#   10.8   no growth classes of the persons; two classes of clusters with
#          their own means of the cluster's intercept and slope factors and
#          their own regression of the persons' slope factor on their
#          intercept factor (`s | sw ON iw`, the mean of s of each class, its
#          variance 0); a cluster random intercept and slope; the growth
#          factors on x and w; the class logit on w:
#          mixture_regression(cluster_random = "slope", n_group_classes = 2,
#          slope_on_intercept = TRUE), 18 parameters. Given its class a
#          cluster is multivariate normal: latents' likelihood is closed
#          form. Its section is at the end of this file, with its own
#          references and tolerances.
#   10.9   growth classes of the persons; the growth factors on a person
#          covariate x and a cluster covariate w; a cluster random intercept;
#          the class logit on x and w with a cluster random effect:
#          mixture_regression(cluster_random = "intercept",
#          random_membership = TRUE), 20 parameters.
#   10.10  the same with two classes of clusters that shift the growth
#          intercept, their logit on w: n_group_classes = 2,
#          group_membership = ~ w, 23 parameters.
#
# Both have a residual variance of each occasion, shared by the classes
# (variance = "occasion"), and one covariance matrix of the person intercept
# and slope (random_covariance = "equal"): Mplus's defaults.
#
# References:
#   Mplus 9.1.1   the posted MODEL commands, ESTIMATOR = ML, STARTS = 0 from
#                 latents' estimates to seven decimals, each example under
#                 five integration rules (fixtures/mplus-ug-two-level-growth.json,
#                 written by fixtures/make-mplus-ug-two-level.R): Gauss-Hermite
#                 with 30 and with 50 points a dimension and the rectangular
#                 rule with 50, all with ADAPTIVE = OFF, and Mplus's adaptive
#                 rule with its default 15 points and with 30. Estimates,
#                 standard errors and log likelihood are those of Mplus's
#                 RESULTS file (eight significant digits: four decimals of
#                 the log likelihood of 10.9, three of 10.10's).
#   independent   (a) the likelihood at a set of estimates summed over a fixed
#                 grid of 401 by 401 points of the two cluster effects, base R;
#                 (b) the exact likelihood of each cluster of a small simulated
#                 design: every assignment of its persons to classes, each a
#                 multivariate normal; the effect on the class logits by
#                 stats::integrate(); the cluster classes summed.
#   recovery      data drawn here in base R from known parameters.
#
# What the rules decide (kit equivalence/ug-two-level-growth, README; mini-ci
# run 20261221-205733). With ADAPTIVE = OFF, 50 Gauss-Hermite points and 50
# rectangular points give one log likelihood, latents' and the fixed grid's,
# and one set of estimates (within 2e-5 and 6e-5 of latents'); 30
# Gauss-Hermite points are 5e-4 (10.9) and 1e-3 (10.10) below it in log
# likelihood and within 9e-4 in estimates. Mplus's adaptive rule is not on it
# with either number of points: the log likelihood it reports is below the
# fixed grid's value at its own estimates (10.9: 0.0009 at 15 points, 0.0075
# at 30; 10.10: 0.17 at 15 points and 0.18 at 30), and under it Mplus leaves
# the starting values for estimates up to 0.03 away whose fixed-grid
# likelihood is lower (10.10: 0.015 lower at 15 points, 0.014 at 30). The
# posted outputs of both examples use that default rule (-5919.508 and
# -11854.498). These are recorded as known differences, each bounded.
#
# Tolerances, stated before the comparison: log likelihood 1e-5 against the
# fixed grid; against Mplus with ADAPTIVE = OFF 1e-4 (10.9) and 1e-3 (10.10)
# for the two 50-point rules (Mplus's last digit) and 2e-3 for 30
# Gauss-Hermite points; number of parameters exact; estimates 1e-4 and
# standard errors 1e-4 against the 50-point Gauss-Hermite run; the fixed-grid
# likelihood at Mplus's estimates of that run within 1e-5 of the one at
# latents'.

ug_growth <- reference_fixture("fixtures/mplus-ug-two-level-growth.json")
ug_fit_covers <- c("mixture_regression()", "logLik.latents_growth_cluster_random()")
ug_table_covers <- c("mixture_regression()", "as.data.frame.latents_growth_cluster_random()")

ug_long <- function(example, names) {
  wide <- utils::read.table(reference_data(sprintf("data/mplus-ug-%s.dat", example)),
                            col.names = names)
  wide$person <- seq_len(nrow(wide))
  long <- stats::reshape(wide, direction = "long", varying = paste0("y", 1:4), v.names = "y",
                         timevar = "time", times = 0:3, idvar = "person")
  long <- long[order(long$person, long$time), ]
  rownames(long) <- NULL
  long
}

ug_growth_fit <- function(data, ...) {
  mixture_regression(y ~ time + x + time:x + w + time:w, data, n_classes = 2, id = "person",
                     class_level = "group", random = ~ 1 + time,
                     common = ~ x + time:x + w + time:w, membership = ~ x + w,
                     variance = "occasion", random_covariance = "equal", cluster = "clus",
                     cluster_random = "intercept", random_membership = TRUE,
                     n_starts = 10, seed = 1, ...)
}

# One value of latents' table of estimates.
ug_ours <- function(estimates, parameter, class = NULL, term = NULL, column = "estimate") {
  at <- estimates$parameter == parameter &
    (if (is.null(class)) TRUE else estimates$class == as.character(class)) &
    (if (is.null(term)) TRUE else estimates$term == term)
  stopifnot("one row of the table of estimates" = sum(at) == 1L)
  estimates[[column]][at]
}

# One value of an Mplus run: `estimate` and `se` are those of its RESULTS
# file (eight significant digits), `printed` the estimate as printed.
ug_theirs <- function(run, level, block, section, name, column) {
  rows <- ug_growth$parameters
  at <- rows$run == run & rows$level == level & rows$block == block &
    rows$section == section & rows$name == name
  stopifnot("one Mplus row" = sum(at) == 1L)
  rows[[c(estimate = "estimate_full", se = "se_full", printed = "estimate")[[column]]]][at]
}

# latents' estimates and Mplus's in one order: one row per parameter with its
# place in latents' table (`parameter`, `class`, `term`), latents' value in
# Mplus's orientation (`ours`), Mplus's (`theirs`) and `sign`, the factor
# between latents' orientation and Mplus's. `block_of(c)` is the Mplus block
# of growth class c (in the first cluster class); Mplus's classes are matched
# to latents' by the growth intercept. Mplus's class logit is its class 1
# against its class 2, latents' its class 2 against its class 1: the same when
# Mplus's class 1 is latents' class 2, the negative otherwise (the standard
# error is the same in both).
ug_growth_pairs <- function(fit, run, block_of, column) {
  estimates <- as.data.frame(fit)
  ours_intercept <- vapply(1:2, \(class) ug_ours(estimates, "coefficient", class, "(Intercept)"),
                           numeric(1))
  theirs_intercept <- vapply(1:2, \(class) {
    ug_theirs(run, "Between Level", block_of(class), "Intercepts", "IB", "printed")
  }, numeric(1))
  ours_of <- vapply(theirs_intercept, \(value) which.min(abs(ours_intercept - value)), integer(1))
  stopifnot("the classes are matched one to one" = !anyDuplicated(ours_of))
  logit_sign <- if (ours_of[[1L]] == 2L) 1 else -1
  first <- block_of(1L)
  pair <- function(quantity, parameter, class, term, theirs, sign = 1) {
    at <- estimates$parameter == parameter & estimates$class == as.character(class) &
      estimates$term == term
    stopifnot("one row of the table of estimates" = sum(at) == 1L)
    data.frame(quantity = quantity, parameter = parameter, class = as.character(class), term = term,
               ours = estimates[[column]][at] * (if (column == "estimate") sign else 1),
               theirs = do.call(ug_theirs, c(list(run), as.list(theirs), list(column))),
               sign = sign)
  }
  classes <- do.call(rbind, lapply(1:2, \(class) rbind(
    pair(sprintf("class %d intercept", class), "coefficient", ours_of[[class]], "(Intercept)",
         c("Between Level", block_of(class), "Intercepts", "IB")),
    pair(sprintf("class %d slope", class), "coefficient", ours_of[[class]], "time",
         c("Between Level", block_of(class), "Intercepts", "SB")))))
  categorical <- "Categorical Latent Variables"
  rbind(
    classes,
    pair("intercept on x", "coefficient", "all", "x", c("Within Level", first, "IW ON", "X")),
    pair("slope on x", "coefficient", "all", "time:x", c("Within Level", first, "SW ON", "X")),
    pair("intercept on w", "coefficient", "all", "w", c("Between Level", first, "IB ON", "W")),
    pair("slope on w", "coefficient", "all", "time:w", c("Between Level", first, "SB ON", "W")),
    do.call(rbind, lapply(0:3, \(time) {
      pair(sprintf("residual variance, occasion %d", time + 1L), "residual_variance", 1,
           sprintf("time=%d", time),
           c("Within Level", first, "Residual Variances", sprintf("Y%d", time + 1L)))
    })),
    pair("person intercept variance", "random_variance", 1, "(Intercept)",
         c("Within Level", first, "Residual Variances", "IW")),
    pair("person slope variance", "random_variance", 1, "time",
         c("Within Level", first, "Residual Variances", "SW")),
    pair("person covariance", "random_covariance", 1, "(Intercept):time",
         c("Within Level", first, "IW WITH", "SW")),
    pair("cluster intercept variance", "cluster_variance", "all", "(Intercept)",
         c("Between Level", first, "Residual Variances", "IB")),
    pair("class logit, intercept", "membership", 2, "(Intercept)",
         c("Within Level", categorical, "Intercepts", "C#1"), logit_sign),
    pair("class logit on x", "membership", 2, "x",
         c("Within Level", categorical, "C#1 ON", "X"), logit_sign),
    pair("class logit on w", "membership", 2, "w",
         c("Between Level", categorical, "C#1 ON", "W"), logit_sign),
    pair("class logit, variance between clusters", "membership_variance", 2, "cluster",
         c("Between Level", categorical, "Residual Variances", "C#1")))
}

# The classes of clusters of example 10.10, in the same layout. Mplus's first
# is the reference of the shift (IB2 fixed at 0) and its logit is its class 1
# against its class 2; latents' first has the lowest intercept and its
# coefficients are of class 2 against class 1.
ug_cluster_class_pairs <- function(fit, run, column) {
  estimates <- as.data.frame(fit)
  second <- "Latent Class Pattern 2 1"
  stopifnot("Mplus's first cluster class has the lower intercept, as latents' has" =
              ug_theirs(run, "Between Level", second, "Means", "IB2", "printed") > 0)
  categorical <- "Categorical Latent Variables"
  pair <- function(quantity, parameter, term, theirs, sign = 1) {
    data.frame(quantity = quantity, parameter = parameter, class = "2", term = term,
               ours = ug_ours(estimates, parameter, 2, term, column) *
                 (if (column == "estimate") sign else 1),
               theirs = do.call(ug_theirs, c(list(run), as.list(theirs), list(column))),
               sign = sign)
  }
  rbind(pair("cluster class 2, shift of the intercept", "cluster_class_shift", "(Intercept)",
             c("Between Level", second, "Means", "IB2")),
        pair("cluster class logit, intercept", "cluster_class_membership", "(Intercept)",
             c("Between Level", categorical, "Intercepts", "CB#1"), -1),
        pair("cluster class logit on w", "cluster_class_membership", "w",
             c("Between Level", categorical, "CB#1 ON", "W"), -1))
}

# Mplus's estimates of a run as a table in the layout of as.data.frame(fit)
# (latents' classes and orientation), from the pairs above: what
# ug_brute_force() reads.
ug_mplus_table <- function(pairs) {
  table <- data.frame(parameter = pairs$parameter, class = pairs$class, term = pairs$term,
                      estimate = pairs$sign * pairs$theirs)
  variance <- table[table$parameter == "membership_variance", ]
  rbind(table, data.frame(parameter = "membership_loading", class = variance$class,
                          term = variance$term, estimate = sqrt(variance$estimate)))
}

# The log likelihood of an example at latents' estimates by independent code:
# base R only, from the table of estimates. Given the cluster's intercept
# effect and its effect on the class logits, a person is a two-component
# mixture of four-variate normals; both effects are summed over a fixed grid
# of 401 by 401 equally spaced points from -8 to 8 standard deviations (no
# placement of nodes, no adaptation), and the cluster classes are summed.
ug_brute_force <- function(fit, data, n_nodes = 401L, reach = 8) {
  estimates <- as.data.frame(fit)
  value <- function(...) ug_ours(estimates, ...)
  times <- 0:3
  wide <- data[data$time == 0, c("person", "clus", "x", "w")]
  outcomes <- t(vapply(split(data$y[order(data$person, data$time)],
                             rep(seq_len(nrow(wide)), each = length(times))),
                       identity, numeric(length(times))))
  stopifnot("four occasions a person, persons in order" =
              identical(as.integer(data$person[data$time == 0]), seq_len(nrow(wide))) &&
              nrow(data) == length(times) * nrow(wide))
  design <- cbind(1, times)
  random <- matrix(c(value("random_variance", 1, "(Intercept)"),
                     value("random_covariance", 1, "(Intercept):time"),
                     value("random_covariance", 1, "(Intercept):time"),
                     value("random_variance", 1, "time")), 2L)
  covariance <- design %*% random %*% t(design) +
    diag(vapply(times, \(time) value("residual_variance", 1, sprintf("time=%d", time)), numeric(1)))
  precision <- solve(covariance)
  log_constant <- -0.5 * (length(times) * log(2 * pi) + as.numeric(determinant(covariance)$modulus))
  # Residuals of each class at a cluster effect of 0, and the three numbers
  # that make the normal exponent a quadratic in the effect.
  pieces <- lapply(1:2, \(k) {
    mean <- outer(rep(1, nrow(wide)), value("coefficient", k, "(Intercept)") +
                    value("coefficient", k, "time") * times) +
      outer(wide$x, value("coefficient", "all", "x") + value("coefficient", "all", "time:x") * times) +
      outer(wide$w, value("coefficient", "all", "w") + value("coefficient", "all", "time:w") * times)
    residual <- outcomes - mean
    list(q0 = rowSums((residual %*% precision) * residual), q1 = rowSums(residual %*% precision))
  })
  q2 <- sum(precision)
  logit <- value("membership", 2, "(Intercept)") + value("membership", 2, "x") * wide$x +
    value("membership", 2, "w") * wide$w
  loading <- value("membership_loading", 2)
  tau <- sqrt(value("cluster_variance"))
  shifts <- c(0, estimates$estimate[estimates$parameter == "cluster_class_shift"])
  nodes <- seq(-reach, reach, length.out = n_nodes)
  log_weight <- outer(stats::dnorm(nodes, log = TRUE), stats::dnorm(nodes, log = TRUE), `+`) +
    2 * log(nodes[[2L]] - nodes[[1L]])
  cluster_ids <- unique(wide$clus)
  cluster_w <- wide$w[match(cluster_ids, wide$clus)]
  class_probability <- if (length(shifts) > 1L) {
    second <- stats::plogis(value("cluster_class_membership", 2, "(Intercept)") +
                              value("cluster_class_membership", 2, "w") * cluster_w)
    cbind(1 - second, second)
  } else matrix(1, length(cluster_ids), 1L)
  log_sum <- function(values) max(values) + log(sum(exp(values - max(values))))
  sum(vapply(seq_along(cluster_ids), \(index) {
    members <- which(wide$clus == cluster_ids[[index]])
    by_class <- vapply(seq_along(shifts), \(g) {
      effect <- tau * nodes + shifts[[g]]
      total <- Reduce(`+`, lapply(members, \(i) {
        density <- vapply(1:2, \(k) {
          log_constant - 0.5 * (pieces[[k]]$q0[[i]] - 2 * effect * pieces[[k]]$q1[[i]] + effect^2 * q2)
        }, numeric(length(nodes)))
        top <- max(density)
        second <- stats::plogis(logit[[i]] + loading * nodes)
        top + log(outer(exp(density[, 1L] - top), 1 - second) +
                    outer(exp(density[, 2L] - top), second))
      }))
      log_sum(total + log_weight)
    }, numeric(1))
    log_sum(log(class_probability[index, ]) + by_class)
  }, numeric(1)))
}

# The runs of an example: the reference (50 Gauss-Hermite points a dimension,
# ADAPTIVE = OFF), the other two with ADAPTIVE = OFF, and the adaptive ones.
ug_runs <- function(example) {
  runs <- ug_growth$fit[ug_growth$fit$example == example, ]
  runs$adaptive <- !grepl("ADAPTIVE = OFF", runs$integration, fixed = TRUE)
  stopifnot("one reference run, with ADAPTIVE = OFF" =
              sum(runs$reference) == 1L && !runs$adaptive[runs$reference],
            "three runs with ADAPTIVE = OFF and two adaptive ones" =
              sum(!runs$adaptive) == 3L && sum(runs$adaptive) == 2L)
  runs
}

# `pairs_of(run, column)` gives the pairs of a run. `tolerance` is that of the
# log likelihood against Mplus's 50-point rules with ADAPTIVE = OFF (the last
# digit of its RESULTS file); the adaptive runs are known differences at the
# same tolerance. `adaptive_gap` bounds, for each adaptive run, how far
# Mplus's log likelihood lies below latents'.
expect_ug_growth <- function(fit, data, example, pairs_of, label, tolerance, adaptive_gap) {
  runs <- ug_runs(example)
  reference <- runs[runs$reference, ]
  ours <- as.numeric(logLik(fit))
  grid_reference <- paste("independent: the likelihood at a set of estimates summed over a",
                          "fixed grid of 401 by 401 points of the two cluster effects, base R")
  # The value of latents' own integration first: against a fixed grid.
  grid_ours <- ug_brute_force(fit, data)
  expect_reference(ours, grid_ours, reference = grid_reference,
                   covers = ug_fit_covers, tolerance = 1e-5,
                   quantity = sprintf("log likelihood at the estimates, %s", label))
  expect_lt(as.data.frame(fit, what = "fit")$quadrature_error, 1e-5)
  # Mplus with ADAPTIVE = OFF: three rules.
  fixed <- runs[!runs$adaptive, ]
  invisible(lapply(seq_len(nrow(fixed)), \(row) {
    expect_reference(ours, fixed$log_likelihood[[row]], reference = ug_growth,
                     covers = ug_fit_covers,
                     tolerance = if (grepl("(30)", fixed$integration[[row]], fixed = TRUE)) 2e-3 else
                       tolerance,
                     quantity = sprintf("log likelihood, %s, Mplus with %s", label,
                                        fixed$integration[[row]]))
  }))
  expect_reference(attr(logLik(fit), "df"), reference$n_parameters, reference = ug_growth,
                   covers = ug_fit_covers, tolerance = 0,
                   quantity = sprintf("number of parameters, %s", label))
  # BIC less minus twice the log likelihood: two printed numbers of Mplus.
  expect_reference(as.data.frame(fit, what = "fit")$bic + 2 * ours,
                   reference$bic + 2 * reference$log_likelihood, reference = ug_growth,
                   covers = ug_table_covers, tolerance = 2e-3,
                   quantity = sprintf("BIC penalty (sample size: the persons), %s", label))
  estimates <- pairs_of(reference$run, "estimate")
  expect_reference(stats::setNames(estimates$ours, estimates$quantity),
                   stats::setNames(estimates$theirs, estimates$quantity), reference = ug_growth,
                   covers = ug_table_covers, tolerance = 1e-4,
                   quantity = sprintf("estimates, %s", label))
  errors <- pairs_of(reference$run, "se")
  expect_reference(stats::setNames(errors$ours, errors$quantity),
                   stats::setNames(errors$theirs, errors$quantity), reference = ug_growth,
                   covers = ug_table_covers, tolerance = 1e-4,
                   quantity = sprintf("standard errors, %s", label))
  # The same maximum: the fixed-grid likelihood at Mplus's estimates.
  expect_reference(ug_brute_force(ug_mplus_table(estimates), data), grid_ours,
                   reference = grid_reference, covers = ug_fit_covers, tolerance = 1e-5,
                   quantity = sprintf("fixed-grid log likelihood at Mplus's estimates (%s) against latents', %s",
                                      reference$integration, label))
  # Mplus's adaptive rule: its log likelihood is below latents', by a bounded
  # amount, and the estimates it ends at have a lower fixed-grid likelihood.
  adaptive <- runs[runs$adaptive, ]
  invisible(lapply(seq_len(nrow(adaptive)), \(row) {
    theirs <- adaptive$log_likelihood[[row]]
    rule <- adaptive$integration[[row]]
    at_theirs <- ug_brute_force(ug_mplus_table(pairs_of(adaptive$run[[row]], "estimate")), data)
    expect_known_difference(
      ours, theirs, reference = ug_growth, covers = ug_fit_covers, tolerance = tolerance,
      quantity = sprintf("log likelihood, %s, Mplus with its adaptive rule (%s)", label, rule),
      reason = sprintf(paste(
        "Mplus's adaptive rule (%s) reports %.3f. At the estimates of that run the fixed",
        "grid of 401 by 401 points gives %.4f, and at latents' %.4f, which is latents' own",
        "value and Mplus's with ADAPTIVE = OFF under three rules: the difference is the",
        "error of Mplus's adaptive integration."), rule, theirs, at_theirs, grid_ours))
    expect_gt(ours - theirs, 0)
    expect_lt(ours - theirs, adaptive_gap)
    expect_lte(at_theirs, grid_ours + 1e-6)
  }))
}

test_that("User's Guide example 10.9 is Mplus's two-level growth mixture", {
  data <- ug_long("ex10.9", c(paste0("y", 1:4), "x", "w", "class", "clus"))
  fit <- ug_growth_fit(data)
  expect_true(fit$converged)
  expect_ug_growth(fit, data, "ex10.9", \(run, column) {
    ug_growth_pairs(fit, run, \(class) sprintf("Latent Class %d", class), column)
  }, "User's Guide example 10.9", tolerance = 1e-4, adaptive_gap = 0.02)
})

test_that("User's Guide example 10.10 is Mplus's growth mixture with classes of clusters", {
  data <- ug_long("ex10.10", c(paste0("y", 1:4), "x", "w", "cluster_class", "class", "clus"))
  fit <- ug_growth_fit(data, n_group_classes = 2, group_membership = ~ w)
  expect_true(fit$converged)
  expect_ug_growth(fit, data, "ex10.10", \(run, column) {
    rbind(ug_growth_pairs(fit, run, \(class) sprintf("Latent Class Pattern 1 %d", class), column),
          ug_cluster_class_pairs(fit, run, column))
  }, "User's Guide example 10.10", tolerance = 1e-3, adaptive_gap = 0.25)
})

# ---- independent code ---------------------------------------------------------

# Occasions within persons within clusters, drawn from the model: a cluster
# has an intercept effect, a standard normal effect on the logit of class 2
# (times `loading`) and a cluster class that shifts the intercept.
ug_draw <- function(seed, sizes, loading, shifts, times = 0:3) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  n_clusters <- length(sizes)
  school <- rep(seq_len(n_clusters), sizes)
  n <- length(school)
  group <- sample(seq_along(shifts), n_clusters, replace = TRUE)
  effect <- stats::rnorm(n_clusters, 0, 0.5) + shifts[group]
  logit_effect <- stats::rnorm(n_clusters)
  class <- 1L + (stats::runif(n) < stats::plogis(loading * logit_effect[school]))
  level <- c(0, 4)[class] + stats::rnorm(n, 0, 0.6) + effect[school]
  long <- data.frame(person = rep(seq_len(n), each = length(times)),
                     school = rep(school, each = length(times)), time = rep(times, n))
  long$y <- rep(level, each = length(times)) +
    rep(c(1, -0.5)[class], each = length(times)) * long$time + stats::rnorm(nrow(long), 0, 0.7)
  long
}

# The exact likelihood of one cluster from the table of estimates: given the
# effect v on the class logits and the cluster class, every assignment of its
# persons to classes is a multivariate normal with covariance
# blockdiag(omega 11' + sigma2 I) + tau2 11'; v is integrated by
# stats::integrate() and the cluster classes are summed.
ug_dense_cluster <- function(rows, estimates) {
  value <- function(...) ug_ours(estimates, ...)
  persons <- unique(rows$person)
  assignments <- as.matrix(expand.grid(rep(list(1:2), length(persons))))
  row_person <- match(rows$person, persons)
  covariance <- outer(row_person, row_person, `==`) * value("random_variance", 1, "(Intercept)") +
    diag(value("residual_variance", 1), nrow(rows)) + value("cluster_variance")
  root <- chol(covariance)
  beta <- vapply(1:2, \(k) c(value("coefficient", k, "(Intercept)"), value("coefficient", k, "time")),
                 numeric(2))
  shifts <- c(0, estimates$estimate[estimates$parameter == "cluster_class_shift"])
  shares <- if (length(shifts) > 1L) {
    estimates$estimate[estimates$parameter == "cluster_class_share"]
  } else 1
  loading <- if (any(estimates$parameter == "membership_loading")) {
    value("membership_loading", 2)
  } else 0
  logit <- value("membership", 2, "(Intercept)")
  n_second <- rowSums(assignments == 2L)
  by_class <- vapply(shifts, \(shift) {
    density <- apply(assignments, 1L, \(classes) {
      row_class <- classes[row_person]
      mean <- beta[1L, row_class] + beta[2L, row_class] * rows$time + shift
      scaled <- backsolve(root, rows$y - mean, transpose = TRUE)
      -0.5 * (nrow(rows) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
    })
    top <- max(density)
    given <- function(effects) {
      vapply(effects, \(effect) {
        probability <- stats::plogis(logit + loading * effect)
        sum(exp(density - top) * probability^n_second *
              (1 - probability)^(length(persons) - n_second)) * stats::dnorm(effect)
      }, numeric(1))
    }
    top + log(if (loading == 0) given(0) / stats::dnorm(0) else
      stats::integrate(given, -Inf, Inf, rel.tol = 1e-12, abs.tol = 0)$value)
  }, numeric(1))
  top <- max(by_class)
  top + log(sum(shares * exp(by_class - top)))
}

test_that("the likelihood is the exact enumeration's, simulated data", {
  reference <- paste("independent: exact cluster likelihood by enumeration of the class",
                     "assignments, stats::integrate() over the effect on the class logits, base R")
  fit_of <- function(data, ...) {
    mixture_regression(y ~ time, data, n_classes = 2, id = "person", class_level = "group",
                       random = "intercept", cluster = "school", cluster_random = "intercept",
                       variance = "equal", random_covariance = "equal", seed = 1, n_starts = 4,
                       vcov_type = "none", ...)
  }
  expect_dense <- function(fit, data, label, tolerance) {
    estimates <- as.data.frame(fit)
    dense <- sum(vapply(split(data, data$school), ug_dense_cluster, numeric(1),
                        estimates = estimates))
    # Two quadratures in the package, a closed form and stats::integrate() here.
    expect_reference(as.numeric(logLik(fit)), dense, reference = reference,
                     covers = ug_fit_covers, tolerance = tolerance,
                     quantity = sprintf("log likelihood at the estimates, %s", label))
  }
  # On a rule of 61 points an effect: 1e-6. (With 30 clusters and a loading of
  # 1.2 the first design's maximum is at a loading of zero, where there is no
  # second integral to compare: 60 clusters and 1.5 give an interior one.)
  logits <- ug_draw(1711, rep(c(3L, 4L), 30L), loading = 1.5, shifts = 0)
  fit <- fit_of(logits, random_membership = TRUE, integration_points = 61)
  expect_gt(ug_ours(as.data.frame(fit), "membership_loading", 2), 0.5)
  expect_dense(fit, logits, "cluster effect on the class logits, 60 clusters of 3 and 4, 61 points",
               1e-6)
  classes <- ug_draw(1712, rep(c(3L, 4L), 20L), loading = 0, shifts = c(0, 3))
  expect_dense(fit_of(classes, n_group_classes = 2, integration_points = 61), classes,
               "two classes of clusters, 40 clusters of 3 and 4, 61 points", 1e-6)
  both <- ug_draw(1713, rep(c(3L, 4L), 20L), loading = 1, shifts = c(0, 3))
  expect_dense(fit_of(both, random_membership = TRUE, n_group_classes = 2, integration_points = 61),
               both, "both, 40 clusters of 3 and 4, 61 points", 1e-6)
  # On the rule the fit chooses itself (doubled until doubling moves the log
  # likelihood by 1e-5 or less): 1e-5.
  expect_dense(fit_of(both, random_membership = TRUE, n_group_classes = 2), both,
               "both, 40 clusters of 3 and 4, the fit's own rule", 1e-5)
})

# ---- recovery -----------------------------------------------------------------

# Each estimate must lie within four of its standard errors (latents' observed
# information, compared with Mplus above) of the parameter that generated the
# data: a two-sided test at about 6e-5 per parameter, fixed before the first
# run. ug_draw() draws growth classes with intercepts 0 and 4 and slopes 1 and
# -0.5, a person intercept variance of 0.36, a residual variance of 0.49, a
# cluster intercept variance of 0.25, a class logit of 0 with a standard
# normal cluster effect times `loading`, and cluster classes of equal size
# that add `shifts` to the intercept. The growth classes are matched by their
# intercept; the class logit is 0 under either numbering.
expect_ug_recovered <- function(fit, loading, shifts, design, seed) {
  estimates <- as.data.frame(fit)
  intercepts <- vapply(1:2, \(class) ug_ours(estimates, "coefficient", class, "(Intercept)"),
                       numeric(1))
  ours_of <- c(which.min(intercepts), which.max(intercepts))
  row <- function(quantity, truth, ...) {
    data.frame(quantity = quantity, truth = truth, estimate = ug_ours(estimates, ...),
               se = ug_ours(estimates, ..., column = "se"))
  }
  rows <- rbind(
    row("lower class, intercept", 0, "coefficient", ours_of[[1L]], "(Intercept)"),
    row("lower class, slope", 1, "coefficient", ours_of[[1L]], "time"),
    row("higher class, intercept", 4, "coefficient", ours_of[[2L]], "(Intercept)"),
    row("higher class, slope", -0.5, "coefficient", ours_of[[2L]], "time"),
    row("residual variance", 0.49, "residual_variance", 1),
    row("person intercept variance", 0.36, "random_variance", 1, "(Intercept)"),
    row("cluster intercept variance", 0.25, "cluster_variance"),
    row("class logit, intercept", 0, "membership", 2, "(Intercept)"),
    if (loading != 0) row("class logit, variance between clusters", loading^2,
                          "membership_variance", 2),
    if (length(shifts) > 1L) rbind(
      row("cluster class 2, shift of the intercept", shifts[[2L]], "cluster_class_shift", 2),
      row("cluster class logit, intercept", 0, "cluster_class_membership", 2, "(Intercept)")))
  stopifnot("every compared parameter has a standard error" = all(is.finite(rows$se)))
  invisible(lapply(seq_len(nrow(rows)), \(index) {
    expect_reference(rows$estimate[[index]], rows$truth[[index]],
                     reference = "independent: recovery of the parameters of data drawn in base R from the model",
                     covers = ug_table_covers, tolerance = 4 * rows$se[[index]],
                     quantity = sprintf("%s, %s, seed %d", design, rows$quantity[[index]], seed),
                     note = "Four standard errors of the estimate (latents' observed information), fixed before the run.")
  }))
}

ug_recovery_fit <- function(data, ...) {
  mixture_regression(y ~ time, data, n_classes = 2, id = "person", class_level = "group",
                     random = "intercept", cluster = "school", cluster_random = "intercept",
                     variance = "equal", random_covariance = "equal", seed = 1, n_starts = 4, ...)
}

test_that("a cluster effect on the class logits is recovered", {
  # 100 clusters of 6 (600 persons, 4 occasions), loading 1.2.
  invisible(lapply(c(1721L, 1722L, 1723L), \(seed) {
    data <- ug_draw(seed, rep(6L, 100L), loading = 1.2, shifts = 0)
    fit <- ug_recovery_fit(data, random_membership = TRUE)
    expect_true(fit$converged)
    expect_ug_recovered(fit, 1.2, 0, "cluster effect on the class logits, 100 clusters of 6", seed)
  }))
})

test_that("classes of clusters are recovered, with and without the effect on the class logits", {
  # 80 clusters of 6 (480 persons, 4 occasions), cluster classes 3 apart.
  invisible(lapply(c(1731L, 1732L, 1733L), \(seed) {
    data <- ug_draw(seed, rep(6L, 80L), loading = 0, shifts = c(0, 3))
    fit <- ug_recovery_fit(data, n_group_classes = 2)
    expect_true(fit$converged)
    expect_ug_recovered(fit, 0, c(0, 3), "two classes of clusters, 80 clusters of 6", seed)
  }))
  invisible(lapply(c(1741L, 1742L), \(seed) {
    data <- ug_draw(seed, rep(6L, 100L), loading = 1.2, shifts = c(0, 3))
    fit <- ug_recovery_fit(data, random_membership = TRUE, n_group_classes = 2)
    expect_true(fit$converged)
    expect_ug_recovered(fit, 1.2, c(0, 3), "both, 100 clusters of 6", seed)
  }))
})

# ---- example 10.8 --------------------------------------------------------------
#
# References:
#   Mplus 9.1.1   the posted input (MLR) under three integration rules, numbers
#                 as printed, three decimals (fixtures/mplus-ug-ex10.8.json,
#                 written by fixtures/make-mplus-ug-ex10.8.R): `posted`, run
#                 unchanged (the default: 15 adaptive points in each of two
#                 dimensions, 100 random starts), and `gh30off` and `gh50off`,
#                 Gauss-Hermite with 30 and 50 points a dimension and
#                 ADAPTIVE = OFF (100 and 20 random starts).
#   independent   the likelihood at a set of estimates with each cluster one
#                 multivariate normal of dense covariance given its class,
#                 base R.
#
# Mplus integrates this model numerically although every part of it is normal
# given the cluster class; latents' likelihood is closed form and equals the
# dense normal. What the rules decide (kit equivalence/ug-two-level-growth,
# README-ex10.8.md): Mplus's printed log likelihood is 0.037 below latents'
# under its default rule, 0.020 above it with 30 fixed Gauss-Hermite points
# and latents' to the printed digit with 50 (-13128.975), while the estimates
# of the two fixed rules are latents' to Mplus's printed digits and the dense
# likelihood at each run's estimates is not above the one at latents'. The
# differences of the log likelihood under the first two rules are the error
# of Mplus's integration, recorded as known differences, each bounded.
#
# Tolerances, stated before the comparison: log likelihood 1e-6 against the
# dense normal and 1e-3 against the 50-point run (Mplus's last printed
# digit); number of parameters exact; estimates and standard errors (the
# sandwich over clusters, vcov_type = "robust", Mplus's MLR) 1e-3 against the
# 50-point run (the reference) and the 30-point run, and 2e-3 and 1e-3
# against the posted run, whose rule moves the estimates by up to 1.3e-3.

ug_ex108 <- reference_fixture("fixtures/mplus-ug-ex10.8.json")

ug_slope_fit <- function(data, ...) {
  mixture_regression(y ~ time + x + time:x + w + time:w, data, n_classes = 1, id = "person",
                     class_level = "group", random = ~ 1 + time, cluster = "clus",
                     cluster_random = "slope", n_group_classes = 2, group_membership = ~ w,
                     slope_on_intercept = TRUE, n_starts = 10, seed = 1, ...)
}

# latents' estimates of example 10.8 and those of an Mplus run in one order:
# latents' place (`parameter`, `class`, `term`), its value in Mplus's
# orientation (`ours`), Mplus's (`theirs`) and `sign`. latents numbers the
# cluster class of the lower intercept first; Mplus's classes are matched by
# the intercept. Mplus's class logit is of its class 1 against its class 2,
# latents' of class 2 against class 1: the negative when Mplus's class 1 is
# latents' class 1.
ug_slope_pairs <- function(fit, run, column) {
  estimates <- as.data.frame(fit)
  rows <- ug_ex108$parameters[ug_ex108$parameters$run == run, ]
  theirs <- function(level, block, section, name, column) {
    at <- rows$level == level & rows$block == block & rows$section == section & rows$name == name
    stopifnot("one Mplus row" = sum(at) == 1L)
    rows[[column]][at]
  }
  within <- "Within Level"
  between <- "Between Level"
  intercepts <- vapply(1:2, \(class) {
    theirs(between, sprintf("Latent Class %d", class), "Intercepts", "IB", "estimate")
  }, numeric(1))
  # Mplus's block of latents' class: the lower intercept is latents' first.
  class_block <- \(class) sprintf("Latent Class %d", order(intercepts)[[class]])
  logit_sign <- if (intercepts[[1L]] < intercepts[[2L]]) -1 else 1
  pair <- function(quantity, parameter, class, term, level, block, section, name, sign = 1) {
    data.frame(quantity = quantity, parameter = parameter, class = as.character(class),
               term = term,
               ours = ug_ours(estimates, parameter, class, term, column) *
                 (if (column == "estimate") sign else 1),
               theirs = theirs(level, block, section, name, column), sign = sign)
  }
  first <- class_block(1L)
  categorical <- "Categorical Latent Variables"
  by_class <- do.call(rbind, lapply(1:2, \(class) rbind(
    pair(sprintf("cluster class %d, slope factor on intercept factor", class),
         "slope_on_intercept", class, "time", between, class_block(class), "Means", "S"),
    pair(sprintf("cluster class %d, mean of the intercept factor", class),
         "cluster_class_mean", class, "(Intercept)", between, class_block(class), "Intercepts",
         "IB"),
    pair(sprintf("cluster class %d, mean of the slope factor", class),
         "cluster_class_mean", class, "time", between, class_block(class), "Intercepts", "SB"))))
  rbind(
    pair("intercept factor on x", "coefficient", 1, "x", within, first, "IW ON", "X"),
    pair("slope factor on x, given the intercept factor", "coefficient", 1, "time:x", within,
         first, "SW ON", "X"),
    pair("residual variance", "residual_variance", 1, "residual", within, first,
         "Residual Variances", "Y1"),
    pair("person intercept variance", "random_variance", 1, "(Intercept)", within, first,
         "Residual Variances", "IW"),
    pair("person slope variance, given the intercept factor", "random_variance", 1, "time",
         within, first, "Residual Variances", "SW"),
    pair("intercept factor on w", "coefficient", 1, "w", between, first, "IB ON", "W"),
    pair("slope factor on w", "coefficient", 1, "time:w", between, first, "SB ON", "W"),
    pair("cluster intercept variance", "cluster_variance", "all", "(Intercept)", between, first,
         "Residual Variances", "IB"),
    pair("cluster slope variance", "cluster_variance", "all", "time", between, first,
         "Residual Variances", "SB"),
    pair("cluster intercept-slope covariance", "cluster_covariance", "all", "(Intercept):time",
         between, first, "SB WITH", "IB"),
    by_class,
    pair("cluster class logit, intercept", "cluster_class_membership", 2, "(Intercept)", between,
         categorical, "Intercepts", "CB#1", logit_sign),
    pair("cluster class logit on w", "cluster_class_membership", 2, "w", between, categorical,
         "CB#1 ON", "W", logit_sign))
}

# Mplus's printed estimates of a run as a table in the layout of
# as.data.frame(fit): what ug_slope_dense() reads.
ug_slope_mplus_table <- function(pairs) {
  data.frame(parameter = pairs$parameter, class = pairs$class, term = pairs$term,
             estimate = pairs$sign * pairs$theirs)
}

# The log likelihood of example 10.8 at a table of estimates by independent
# code, base R only: given its class a cluster of n persons is one normal of
# 4n dimensions with the dense covariance of the persons' blocks
# Z G_g Z' + sigma2 I plus Z T Z' over the whole cluster; the two classes are
# summed with their probabilities given w.
ug_slope_dense <- function(table, data) {
  value <- function(...) ug_ours(table, ...)
  cluster_covariance <- matrix(c(value("cluster_variance", "all", "(Intercept)"),
                                 rep(value("cluster_covariance", "all", "(Intercept):time"), 2L),
                                 value("cluster_variance", "all", "time")), 2L)
  first <- value("random_variance", 1, "(Intercept)")
  log_sum <- function(values) max(values) + log(sum(exp(values - max(values))))
  sum(vapply(split(data, data$clus), \(rows) {
    design <- cbind(1, rows$time)
    by_class <- vapply(1:2, \(g) {
      regression <- value("slope_on_intercept", g, "time")
      random <- matrix(c(first, regression * first, regression * first,
                         regression^2 * first + value("random_variance", 1, "time")), 2L)
      mean <- value("cluster_class_mean", g, "(Intercept)") +
        value("cluster_class_mean", g, "time") * rows$time +
        value("coefficient", 1, "x") * rows$x + value("coefficient", 1, "w") * rows$w +
        (value("coefficient", 1, "time:x") + regression * value("coefficient", 1, "x")) *
        rows$time * rows$x + value("coefficient", 1, "time:w") * rows$time * rows$w
      covariance <- design %*% cluster_covariance %*% t(design) +
        outer(rows$person, rows$person, `==`) * (design %*% random %*% t(design)) +
        diag(value("residual_variance", 1, "residual"), nrow(rows))
      root <- chol(covariance)
      scaled <- backsolve(root, rows$y - mean, transpose = TRUE)
      -0.5 * (nrow(rows) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
    }, numeric(1))
    second <- stats::plogis(value("cluster_class_membership", 2, "(Intercept)") +
                              value("cluster_class_membership", 2, "w") * rows$w[[1L]])
    log_sum(log(c(1 - second, second)) + by_class)
  }, numeric(1)))
}

# One Mplus run of example 10.8 against the fit: estimates and standard errors
# within their tolerances, and its printed log likelihood: latents' within
# 1e-3 (`low` and `high` `NULL`), or a known difference lying between
# `ours + low` and `ours + high`.
expect_ug_slope_run <- function(fit, data, run, rule, estimate_tolerance, dense_ours,
                                low = NULL, high = NULL) {
  label <- sprintf("User's Guide example 10.8, Mplus with %s", rule)
  ours <- as.numeric(logLik(fit))
  theirs <- ug_ex108$fit$log_likelihood[ug_ex108$fit$run == run]
  stopifnot("one Mplus run" = length(theirs) == 1L)
  estimates <- ug_slope_pairs(fit, run, "estimate")
  expect_identical(nrow(estimates), 18L)
  expect_reference(stats::setNames(estimates$ours, estimates$quantity),
                   stats::setNames(estimates$theirs, estimates$quantity), reference = ug_ex108,
                   covers = ug_table_covers, tolerance = estimate_tolerance,
                   quantity = sprintf("estimates, %s", label))
  errors <- ug_slope_pairs(fit, run, "se")
  expect_reference(stats::setNames(errors$ours, errors$quantity),
                   stats::setNames(errors$theirs, errors$quantity), reference = ug_ex108,
                   covers = ug_table_covers, tolerance = 1e-3,
                   quantity = sprintf("standard errors (sandwich over clusters; Mplus MLR), %s",
                                      label))
  at_theirs <- ug_slope_dense(ug_slope_mplus_table(estimates), data)
  # The same maximum: the exact likelihood at Mplus's estimates is not above latents'.
  expect_lte(at_theirs, dense_ours + 1e-6)
  expect_gt(at_theirs, dense_ours - 0.05)
  if (is.null(low)) {
    expect_reference(ours, theirs, reference = ug_ex108, covers = ug_fit_covers,
                     tolerance = 1e-3, quantity = sprintf("log likelihood, %s", label))
    return(invisible(NULL))
  }
  expect_known_difference(
    ours, theirs, reference = ug_ex108, covers = ug_fit_covers, tolerance = 1e-3,
    quantity = sprintf("log likelihood, %s", label),
    reason = sprintf(paste(
      "Mplus integrates this model numerically (%s) and prints %.3f. Given the cluster",
      "class the model is multivariate normal: the dense normal likelihood gives %.4f at",
      "latents' estimates, latents' own closed-form value, and %.4f at this run's printed",
      "estimates (three decimals). Mplus's value is 0.037 below latents' under its default",
      "rule, 0.020 above it with 30 Gauss-Hermite points and ADAPTIVE = OFF, and latents'",
      "to the printed digit with 50: the difference is the error of Mplus's integration."),
      rule, theirs, dense_ours, at_theirs))
  expect_gt(theirs - ours, low)
  expect_lt(theirs - ours, high)
}

test_that("User's Guide example 10.8 is Mplus's two-level growth model with classes of clusters", {
  data <- ug_long("ex10.8", c(paste0("y", 1:4), "x", "w", "dummy", "clus"))
  fit <- ug_slope_fit(data, vcov_type = "robust")
  label <- "User's Guide example 10.8"
  expect_true(fit$converged)
  ours <- as.numeric(logLik(fit))
  dense_reference <- paste("independent: the likelihood at a set of estimates with each cluster",
                           "one multivariate normal of dense covariance given its class, base R")
  dense_ours <- ug_slope_dense(as.data.frame(fit), data)
  expect_reference(ours, dense_ours, reference = dense_reference, covers = ug_fit_covers,
                   tolerance = 1e-6,
                   quantity = sprintf("log likelihood at the estimates, %s", label))
  posted <- ug_ex108$fit[ug_ex108$fit$run == "posted", ]
  expect_reference(attr(logLik(fit), "df"), unique(ug_ex108$fit$n_parameters),
                   reference = ug_ex108, covers = ug_fit_covers, tolerance = 0,
                   quantity = sprintf("number of parameters, %s", label))
  # BIC less minus twice the log likelihood: two printed numbers of Mplus.
  expect_reference(as.data.frame(fit, what = "fit")$bic + 2 * ours,
                   posted$bic + 2 * posted$log_likelihood, reference = ug_ex108,
                   covers = ug_table_covers, tolerance = 2e-3,
                   quantity = sprintf("BIC penalty (sample size: the persons), %s", label))
  expect_ug_slope_run(fit, data, "gh50off", "50 Gauss-Hermite points a dimension, ADAPTIVE = OFF",
                      1e-3, dense_ours)
  expect_ug_slope_run(fit, data, "gh30off", "30 Gauss-Hermite points a dimension, ADAPTIVE = OFF",
                      1e-3, dense_ours, low = 0, high = 0.03)
  expect_ug_slope_run(fit, data, "posted", "its default rule (15 adaptive points a dimension)",
                      2e-3, dense_ours, low = -0.05, high = 0)
})
