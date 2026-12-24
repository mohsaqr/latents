# The random-effect latent class model with a second level (LCA-18):
# fmm(vars = <list of blocks>, categorical =), R/factor-mixture-categorical-blocks.R.
#
# Within profile k a subject has f ~ N(0, psi) and each block b its own
# g_b ~ N(0, omega); item j at position l of block b has
# logit P(u = 1) = lambda_l (f + g_b) - tau_kj.

# Two profiles, `n_blocks` blocks of the same `length(loadings)` items; the
# profiles' thresholds two logits apart, and `apart` more.
fmb_sample <- function(n = 400, seed = 21, n_blocks = 2, loadings = c(1.2, 0.8),
                       omega = 0.8, psi = 1, apart = 0) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  size <- length(loadings)
  profile <- rbinom(n, 1, 0.4) + 1L
  f <- rnorm(n, 0, sqrt(psi))
  thresholds <- rbind(rep(seq(-1.5, -0.5, length.out = size), n_blocks) - apart / 2,
                      rep(seq(0.5, 1.5, length.out = size), n_blocks) + apart / 2)
  columns <- lapply(seq_len(n_blocks), function(block) {
    g <- rnorm(n, 0, sqrt(omega))
    vapply(seq_len(size), function(position) {
      item <- (block - 1L) * size + position
      rbinom(n, 1, plogis(loadings[position] * (f + g) - thresholds[profile, item]))
    }, numeric(n))
  })
  frame <- as.data.frame(do.call(cbind, columns))
  names(frame) <- sprintf("t%d_i%d", rep(seq_len(n_blocks), each = size),
                          rep(seq_len(size), n_blocks))
  frame
}
fmb_blocks <- function(frame, n_blocks = 2) {
  split(names(frame), rep(seq_len(n_blocks), each = ncol(frame) / n_blocks))
}
fmb_fit <- function(data = fmb_sample(), n_blocks = 2, ...) {
  quietly(fmm(data, unname(fmb_blocks(data, n_blocks)), n_profiles = 2,
              categorical = names(data), n_starts = 2, n_screen = 6, seed = 3, ...))
}

# The likelihood of one response pattern, summed by the trapezoid rule over
# the subject factor and, inside it, over each block factor (801 points from
# -10 to 10 standard deviations each): written here from the model, not from
# the package's code. A missing response contributes a factor of one.
fmb_pattern <- function(u, block_of, pi, thresholds, item_loading, psi, omega,
                        points = 801L) {
  f <- seq(-10, 10, length.out = points) * sqrt(psi)
  g <- seq(-10, 10, length.out = points) * sqrt(omega)
  f_weight <- dnorm(f, 0, sqrt(psi)) * (f[2] - f[1])
  g_weight <- dnorm(g, 0, sqrt(omega)) * (g[2] - g[1])
  sum(vapply(seq_along(pi), function(k) {
    blocks <- vapply(split(seq_along(u), block_of), function(items) {
      items <- items[!is.na(u[items])]
      product <- Reduce(`*`, lapply(items, function(item) {
        p <- plogis(item_loading[item] * outer(f, g, `+`) - thresholds[k, item])
        if (u[item] == 1) p else 1 - p
      }), matrix(1, points, points))
      drop(product %*% g_weight)
    }, numeric(points))
    pi[k] * sum(f_weight * apply(blocks, 1L, prod))
  }, numeric(1)))
}
# The same by integrate(), nested, for a check of the trapezoid sum.
fmb_pattern_integrate <- function(u, block_of, pi, thresholds, item_loading, psi, omega) {
  sum(vapply(seq_along(pi), function(k) {
    inner <- function(f, items) {
      integrate(function(g) {
        vapply(g, function(value) {
          p <- plogis(item_loading[items] * (f + value) - thresholds[k, items])
          prod(ifelse(u[items] == 1, p, 1 - p))
        }, numeric(1)) * dnorm(g, 0, sqrt(omega))
      }, -Inf, Inf, rel.tol = 1e-10)$value
    }
    pi[k] * integrate(function(f) {
      vapply(f, function(value) {
        prod(vapply(split(seq_along(u), block_of), function(items) inner(value, items),
                    numeric(1)))
      }, numeric(1)) * dnorm(f, 0, sqrt(psi))
    }, -Inf, Inf, rel.tol = 1e-10)$value
  }, numeric(1)))
}

# The estimates of a fit of blocks of two items, by column.
fmb_parameters <- function(fit) {
  thresholds <- get_results(fit, "thresholds")
  variances <- get_results(fit, "factor_covariances")
  list(pi = get_results(fit, "profile_probabilities")$probability,
       thresholds = rbind(subset(thresholds, profile == 1)$threshold,
                          subset(thresholds, profile == 2)$threshold),
       item_loading = subset(get_results(fit, "loadings"), profile == 1)$loading,
       block_of = rep(seq_along(fit$blocks), lengths(fit$blocks)),
       psi = subset(variances, factor == "factor_1" & profile == 1)$covariance,
       omega = subset(variances, factor == "block" & profile == 1)$covariance)
}
# The log likelihood of every row of `data` by the trapezoid sum.
fmb_check <- function(fit, data) {
  values <- fmb_parameters(fit)
  key <- do.call(paste, data)
  patterns <- data[!duplicated(key), , drop = FALSE]
  counts <- as.vector(table(factor(key, levels = unique(key))))
  sum(counts * log(vapply(seq_len(nrow(patterns)), function(row) {
    do.call(fmb_pattern, c(list(u = unlist(patterns[row, ])), values))
  }, numeric(1))))
}

# The profiles four logits apart: with them two apart the likelihood of 500
# subjects has its maximum on a boundary (a threshold near 17, also the end
# of a climb from the generating values; mini-ci run 20261221-224449), which
# the starts of the one-level model did not reach.
small <- fmb_sample(n = 500, n_blocks = 3, apart = 2)
small_fit <- fmb_fit(small, n_blocks = 3)

test_that("the marginal likelihood equals nested integration over both factors", {
  expect_true(small_fit$converged)
  expect_false(small_fit$boundary)
  values <- fmb_parameters(small_fit)
  # The trapezoid sum of the test against integrate(), on two patterns.
  invisible(lapply(c(1L, 37L), function(row) {
    u <- unlist(small[row, ])
    expect_equal(do.call(fmb_pattern, c(list(u = u), values)),
                 do.call(fmb_pattern_integrate, c(list(u = u), values)), tolerance = 1e-8)
  }))
  expect_equal(as.numeric(logLik(small_fit)), fmb_check(small_fit, small), tolerance = 1e-9)
  # Rasch loadings: one free subject variance and the block variance.
  rasch <- fmb_fit(small, n_blocks = 3, loadings = "rasch")
  expect_true(rasch$converged)
  expect_equal(fmb_parameters(rasch)$item_loading, rep(1, 6))
  expect_equal(as.numeric(logLik(rasch)), fmb_check(rasch, small), tolerance = 1e-9)
})

test_that("the scores are the gradient of the nested quadrature sum", {
  spec <- small_fit$spec
  design <- small_fit$design
  rule <- latents:::.quadrature_rule(11L)
  set.seed(4)
  theta <- coef(small_fit) + rnorm(spec$n, 0, 0.1)
  at <- latents:::.fmc_at(theta, spec, design, rule)
  total <- function(point) {
    sum(design$weights *
          latents:::.fmc_evaluate(point, spec, design, at$grid, scores = FALSE)$log_likelihood)
  }
  numeric_gradient <- vapply(seq_along(theta), function(j) {
    h <- 1e-5
    up <- theta
    down <- theta
    up[j] <- up[j] + h
    down[j] <- down[j] - h
    (total(up) - total(down)) / (2 * h)
  }, numeric(1))
  expect_equal(unname(at$score), numeric_gradient, tolerance = 1e-6)
  expect_named(at$score, c("logit.profile_2",
                           sprintf("threshold.profile_%d.%s.1", rep(1:2, 6),
                                   rep(names(small), each = 2)),
                           "loading.shared.t1_i1", "loading.shared.t1_i2",
                           "log_block_variance.shared"))
})

test_that("with no block variance the model is the one-level random-effect model", {
  spec <- small_fit$spec
  design <- small_fit$design
  theta <- coef(small_fit)
  theta[["log_block_variance.shared"]] <- log(1e-14)
  rule <- latents:::.quadrature_rule(41L)
  two_level <- latents:::.fmc_at(theta, spec, design, rule, scores = FALSE)$log_likelihood
  # The one-level model with every item's loading that of its position.
  one <- latents:::.fmc_spec(names(small), rep("binary", 6), rep(2L, 6), 2L)
  parameters <- latents:::.fmc_unpack(theta, spec)
  point <- latents:::.fmc_pack(one, list(
    pi = exp(parameters$log_pi), thresholds = parameters$thresholds,
    loadings = parameters$loadings, means = c(0, 0), variances = c(1, 1)))
  one_level <- latents:::.fmc_at(point, one, design, rule, scores = FALSE)$log_likelihood
  expect_equal(two_level, one_level, tolerance = 1e-9)
})

test_that("the fit is invariant to the order of the profiles, the subjects and the blocks", {
  spec <- small_fit$spec
  design <- small_fit$design
  rule <- latents:::.quadrature_rule(21L)
  theta <- coef(small_fit)
  parameters <- latents:::.fmc_unpack(theta, spec)
  swapped <- latents:::.fmc_pack(spec, list(
    pi = rev(exp(parameters$log_pi)),
    thresholds = lapply(parameters$thresholds, function(block) block[2:1, , drop = FALSE]),
    loadings = parameters$loadings[2:1, , drop = FALSE], means = c(0, 0),
    variances = parameters$variances, block_variances = parameters$block_variances))
  expect_equal(latents:::.fmc_at(swapped, spec, design, rule, scores = FALSE)$log_likelihood,
               latents:::.fmc_at(theta, spec, design, rule, scores = FALSE)$log_likelihood,
               tolerance = 1e-12)
  set.seed(8)
  shuffled <- small[sample(nrow(small)), ]
  refit <- fmb_fit(shuffled, n_blocks = 3)
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(small_fit)), tolerance = 1e-9)
  expect_equal(sort(abs(coef(refit))), sort(abs(coef(small_fit))), tolerance = 1e-4)
  # The second block named first: the same model, the loadings named after
  # the new first block's items.
  reordered <- quietly(fmm(small, list(c("t2_i1", "t2_i2"), c("t1_i1", "t1_i2"),
                                       c("t3_i1", "t3_i2")),
                           n_profiles = 2, categorical = names(small),
                           n_starts = 2, n_screen = 6, seed = 3))
  expect_named(coef(reordered)[c("loading.shared.t2_i1", "loading.shared.t2_i2")])
  expect_equal(as.numeric(logLik(reordered)), as.numeric(logLik(small_fit)), tolerance = 1e-9)
  expect_equal(get_results(reordered, "factor_covariances")$covariance,
               get_results(small_fit, "factor_covariances")$covariance, tolerance = 1e-4)
})

test_that("the tables carry the block factor and the marginal response probabilities", {
  covariances <- get_results(small_fit, "factor_covariances")
  expect_s3_class(covariances, "data.frame")
  expect_identical(covariances$factor, c("factor_1", "factor_1", "block", "block"))
  expect_identical(covariances$covariance[1:2], c(1, 1))
  expect_true(all(is.na(covariances$standard_error[1:2])))
  expect_true(all(covariances$standard_error[3:4] > 0))
  loadings <- get_results(small_fit, "loadings")
  expect_equal(subset(loadings, indicator == "t1_i1")$loading,
               subset(loadings, indicator == "t2_i1")$loading)
  # Each profile's probability of a response, averaged over f + g.
  values <- fmb_parameters(small_fit)
  responses <- subset(get_results(small_fit, "responses"), category == "1")
  expected <- vapply(seq_len(nrow(responses)), function(row) {
    item <- match(responses$indicator[row], names(small))
    integrate(function(z) {
      plogis(values$item_loading[item] * z - values$thresholds[responses$profile[row], item]) *
        dnorm(z, 0, sqrt(values$psi + values$omega))
    }, -Inf, Inf, rel.tol = 1e-10)$value
  }, numeric(1))
  expect_equal(responses$probability, expected, tolerance = 1e-7)
  expect_match(capture.output(print(small_fit))[1], "Random-effect latent class model with blocks")
  expect_s3_class(as.data.frame(summary(small_fit)), "data.frame")
  expect_equal(nrow(as.data.frame(small_fit)), small_fit$n_parameters)
  expect_true(all(is.finite(sqrt(diag(vcov(small_fit, type = "robust"))))))
})

test_that("missing responses, and a whole block missing, are integrated out", {
  holed <- small
  holed$t1_i2[1:30] <- NA
  holed[31:60, c("t2_i1", "t2_i2")] <- NA
  fit <- fmb_fit(holed, n_blocks = 3, missing = "fiml")
  expect_true(fit$converged)
  expect_identical(fit$n_informative, 500L)
  expect_equal(as.numeric(logLik(fit)), fmb_check(fit, holed), tolerance = 1e-9)
})

test_that("a block variance of zero is held at its bound, flagged and has no error of its own", {
  flat <- fmb_sample(n = 500, seed = 2, n_blocks = 3, omega = 0)
  fit <- NULL
  expect_warning(fit <- fmm(flat, unname(fmb_blocks(flat, 3)), n_profiles = 2,
                            categorical = names(flat), n_starts = 2, n_screen = 6, seed = 3),
                 class = "latents_boundary")
  expect_true(fit$boundary)
  expect_true(fit$block_variance_boundary)
  expect_equal(get_results(fit, "factor_covariances")$covariance[3], 1e-4)
  coefficients <- get_results(fit, "coefficients")
  # No member of profile 2 answers 0 to either item of the first wave: their
  # thresholds are at the edge as well.
  expect_identical(coefficients$parameter[coefficients$boundary],
                   c("threshold.profile_2.t1_i1.1", "threshold.profile_2.t1_i2.1",
                     "log_block_variance.shared"))
  expect_identical(is.na(coefficients$standard_error), coefficients$boundary)
})

test_that("blocks that do not define the model are refused by class", {
  blocks <- unname(fmb_blocks(small, 3))
  refit <- function(vars, ...) {
    fmm(small, vars, n_profiles = 2, categorical = names(small), n_starts = 1,
        n_screen = 1, seed = 1, ...)
  }
  # One block, blocks of unequal length, an item in two blocks, a block that
  # is not a character vector.
  expect_error(refit(list(names(small))), class = "latents_bad_argument")
  expect_error(refit(list(c("t1_i1", "t1_i2"), c("t2_i1", "t2_i2"), "t3_i1")),
               class = "latents_bad_argument")
  expect_error(refit(list(c("t1_i1", "t1_i2"), c("t2_i1", "t2_i2"), c("t3_i1", "t1_i1"))),
               class = "latents_bad_argument")
  expect_error(refit(list(c("t1_i1", "t1_i2"), 3:4)), class = "latents_bad_argument")
  expect_error(refit(blocks, intercepts = "equal"), class = "latents_bad_argument")
  expect_error(refit(blocks, loadings = "varying"), class = "latents_bad_argument")
  expect_error(refit(blocks, factor_variances = "varying"), class = "latents_bad_argument")
  # Blocks are a model of binary indicators, without clusters or covariates.
  expect_error(fmm(small, blocks, n_profiles = 2), class = "latents_bad_argument")
  clustered <- transform(small, school = rep(1:50, 10))
  expect_error(fmm(clustered, blocks, n_profiles = 2, categorical = names(small),
                   cluster = "school", n_group_classes = 2),
               class = "latents_bad_argument")
  ordinal <- small
  ordinal$t1_i1 <- ordinal$t1_i1 + 1
  expect_error(fmm(ordinal, blocks, n_profiles = 2,
                   categorical = setdiff(names(ordinal), "t1_i1"), ordinal = "t1_i1",
                   n_starts = 1, n_screen = 1),
               class = "latents_bad_argument")
})

test_that("indicators given as a character vector fit the one-level model as before", {
  flat <- quietly(fmm(small, names(small), n_profiles = 2, categorical = names(small),
                      n_starts = 1, n_screen = 2, seed = 3))
  expect_null(flat$blocks)
  expect_false("log_block_variance.shared" %in% names(coef(flat)))
  expect_identical(flat$vars, small_fit$vars)
})

test_that("simulate() draws the block factors: items of a block share them, blocks do not", {
  # A fit whose block factor carries nearly everything (variance 25) and
  # whose subject factor is the unit one of free loadings, thresholds zero:
  # two items of a block then agree far more often than items of two blocks.
  loud <- small_fit
  loud$parameters$block_variances <- 25
  loud$parameters$thresholds <- lapply(loud$parameters$thresholds, function(cuts) cuts * 0)
  drawn <- simulate(loud, seed = 4, n = 4000)
  responses <- as.data.frame(lapply(drawn[names(small)], function(column) as.integer(factor(column))))
  agreement <- function(first, second) mean(responses[[first]] == responses[[second]])
  expect_identical(nrow(responses), 4000L)
  expect_gt(agreement("t1_i1", "t1_i2"), 0.75)
  expect_lt(agreement("t1_i1", "t2_i1"), 0.65)
  expect_identical(simulate(loud, seed = 4, n = 50), simulate(loud, seed = 4, n = 50))
})

test_that("a start with blocks is the latent class model's, perturbed, with weak factors", {
  spec <- small_fit$spec
  design <- small_fit$design
  set.seed(5)
  start <- latents:::.fmc_start(spec, design)
  expect_named(start, names(coef(small_fit)))
  expect_true(all(is.finite(start)))
  parameters <- latents:::.fmc_unpack(start, spec)
  expect_true(all(parameters$loadings >= 0.1 & parameters$loadings <= 0.5))
  expect_identical(parameters$variances, c(1, 1))
  expect_true(parameters$block_variances >= 0.25 && parameters$block_variances <= 1)
  # The latent class model's EM written here, item by item, from the same
  # random shares: 25 iterations, a half added to each response count.
  set.seed(5)
  n <- design$n_patterns
  shares <- matrix(rexp(n * 2)^2, n, 2)
  shares <- shares / rowSums(shares)
  u <- design$values
  proportion <- function(shares) {
    vapply(seq_len(ncol(u)), function(item) {
      vapply(1:2, function(k) {
        seen <- !is.na(u[, item])
        (sum(design$weights[seen] * shares[seen, k] * (u[seen, item] == 2)) + 0.5) /
          (sum(design$weights[seen] * shares[seen, k]) + 1)
      }, numeric(1))
    }, numeric(2))
  }
  for (iteration in 1:25) {  # EM is a recursion on the last shares
    p <- proportion(shares)
    size <- colSums(design$weights * shares) / sum(design$weights)
    joint <- vapply(1:2, function(k) {
      size[k] * apply(u, 1, function(row) {
        prod(ifelse(is.na(row), 1, ifelse(row == 2, p[k, ], 1 - p[k, ])))
      })
    }, numeric(n))
    shares <- joint / rowSums(joint)
  }
  expected <- -qlogis(proportion(shares))
  # The perturbation, drawn next: one standard deviation between 0 and 0.75,
  # then a normal value for every threshold.
  spread <- runif(1, 0, 0.75)
  noise <- matrix(rnorm(2 * ncol(u), 0, spread), 2)
  expect_equal(unname(vapply(parameters$thresholds, function(cuts) cuts[, 1], numeric(2))),
               expected + noise, tolerance = 1e-10)
  expect_equal(exp(parameters$log_pi),
               colSums(design$weights * shares) / sum(design$weights), tolerance = 1e-10)
  # The profiles of a start are apart (the sample's classes are four logits
  # apart), not the same up to the partition's noise.
  expect_gt(mean(abs(expected[1, ] - expected[2, ])), 0.5)
  # With Rasch loadings the factor's variance is the weak one.
  rasch <- quietly(fmm(small, unname(fmb_blocks(small, 3)), n_profiles = 2,
                       categorical = names(small), loadings = "rasch", max_iter = 0,
                       n_starts = 1, n_screen = 1, seed = 3))
  set.seed(5)
  weak <- latents:::.fmc_unpack(latents:::.fmc_start(rasch$spec, rasch$design), rasch$spec)
  expect_true(all(weak$loadings == 1))
  expect_true(all(weak$variances >= 0.01 & weak$variances <= 0.25))
  expect_true(weak$block_variances >= 0.25 * weak$variances[1] &&
                weak$block_variances <= weak$variances[1])
})

test_that("the start of a model without blocks is the one it always was", {
  flat <- quietly(fmm(small, names(small), n_profiles = 2, categorical = names(small),
                      max_iter = 0, n_starts = 1, n_screen = 1, seed = 3))
  set.seed(5)
  start <- latents:::.fmc_unpack(latents:::.fmc_start(flat$spec, flat$design), flat$spec)
  # Loadings between 0.5 and 1.5, as released; the same seed, the same start.
  expect_true(all(start$loadings >= 0.5 & start$loadings <= 1.5))
  set.seed(5)
  again <- latents:::.fmc_unpack(latents:::.fmc_start(flat$spec, flat$design), flat$spec)
  expect_identical(start, again)
})

test_that("the search is not below a climb from the generating values", {
  spec <- small_fit$spec
  design <- small_fit$design
  truth <- coef(small_fit)
  truth[] <- 0
  truth[["logit.profile_2"]] <- qlogis(0.4)
  thresholds <- rbind(rep(c(-2.5, -1.5), 3), rep(c(1.5, 2.5), 3))
  truth[sprintf("threshold.profile_%d.%s.1", rep(1:2, 6), rep(names(small), each = 2))] <-
    as.vector(thresholds)
  truth[c("loading.shared.t1_i1", "loading.shared.t1_i2")] <- c(1.2, 0.8)
  truth[["log_block_variance.shared"]] <- log(0.8)
  climbed <- latents:::.fmb_ascent(truth, spec, design, latents:::.quadrature_rule(31L),
                                   max_iter = 500L, tolerance = 0.05,
                                   min_factor_variance = 1e-4)
  expect_gte(as.numeric(logLik(small_fit)), climbed$log_likelihood - 1e-3)
})

test_that("a climb ending where the two profiles coincide is flagged and has no Wald inference", {
  # The stationary point the starts before 1.8.8 reached (equivalence/lca-level2):
  # both profiles at the one-profile maximum. A climb from it stays there.
  data <- fmb_sample(n = 400, seed = 21)
  call <- function(n_profiles = 2, ...) {
    fmm(data, unname(fmb_blocks(data)), n_profiles = n_profiles, categorical = names(data),
        n_starts = 2, n_screen = 6, seed = 3, ...)
  }
  one <- quietly(call(n_profiles = 1))
  shell <- quietly(call(max_iter = 0))
  start <- coef(shell)
  shared <- intersect(names(start), names(coef(one)))
  start[shared] <- coef(one)[shared]
  first <- grep("profile_1", names(coef(one)), value = TRUE)
  start[first] <- coef(one)[first]
  start[sub("profile_1", "profile_2", first)] <- coef(one)[first]
  # Equal proportions: the quasi-Newton runs then move both profiles alike.
  start[["logit.profile_2"]] <- 0
  shell$coefficients <- start
  started <- NULL
  expect_warning(started <- latents:::.latents_bootstrap_refit(shell, function() call()),
                 class = "latents_coincident_profiles")
  fit <- started$fit
  expect_true(started$warm)
  expect_true(fit$converged)
  expect_true(fit$coincident_profiles)
  expect_true(fit$boundary)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(one)), tolerance = 1e-8)
  expect_error(vcov(fit), class = "latents_boundary_fit")
  expect_true(all(is.na(get_results(fit, "coefficients")$standard_error)))
  # The search itself, from the latent class model's starts, does not end there.
  searched <- quietly(call())
  expect_false(searched$coincident_profiles)
  expect_gt(as.numeric(logLik(searched)), as.numeric(logLik(fit)))
})
