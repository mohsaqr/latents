# Factor mixture models of categorical indicators (FMM-04, LCA-12):
# fmm(categorical =, ordinal =, count =), R/factor-mixture-categorical.R.

# A two-profile mixture IRT sample of six binary items: thresholds and
# loadings in each profile (`equal = TRUE`: shared thresholds and loadings,
# profiles differing in the factor's mean and variance).
fmc_sample <- function(n = 600, seed = 11, equal = FALSE) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  profile <- rbinom(n, 1, 0.45) + 1L
  f <- rnorm(n, if (equal) c(0, 1)[profile] else 0, c(1, 1.4)[profile])
  thresholds <- if (equal) {
    rbind(c(0, 0.5, -0.5, 0.3, -0.3, 0), c(0, 0.5, -0.5, 0.3, -0.3, 0))
  } else {
    rbind(c(-1.5, -1, -1.2, 1.5, 1, 1.2), c(1.5, 1, 1.2, -1.5, -1, -1.2))
  }
  loadings <- if (equal) {
    rbind(rep(c(1, 1.3), 3), rep(c(1, 1.3), 3))
  } else {
    rbind(c(1, 1.2, 0.8, 1.4, 1, 0.9), c(1, 0.7, 1.3, 0.8, 1.1, 1.2))
  }
  values <- vapply(1:6, function(item) {
    rbinom(n, 1, plogis(loadings[profile, item] * f - thresholds[profile, item]))
  }, numeric(n))
  frame <- as.data.frame(values)
  names(frame) <- paste0("u", 1:6)
  frame
}

fmc_fit <- function(data = fmc_sample(), ...) {
  quietly(fmm(data, names(data), n_profiles = 2, categorical = names(data),
              n_starts = 2, n_screen = 6, seed = 3, ...))
}

test_that("the scores are the gradient of the quadrature sum, every family and switch", {
  set.seed(2)
  n <- 150
  f <- rnorm(n)
  values <- cbind(rbinom(n, 1, plogis(f)) + 1, sample(1:4, n, TRUE),
                  rpois(n, exp(0.3 + 0.4 * f)), rbinom(n, 1, 0.4) + 1)
  values[sample(length(values), 15)] <- NA
  design <- .fmc_design(values)
  switches <- list(c("varying", "varying", "equal"), c("equal", "equal", "varying"),
                   c("rasch", "varying", "varying"), c("equal", "varying", "varying"))
  invisible(lapply(c("adjacent", "cumulative"), function(model) {
    lapply(switches, function(switch) {
      spec <- .fmc_spec(c("a", "b", "c", "d"), c("binary", "ordinal", "count", "binary"),
                        c(2, 4, NA, 2), 2, loadings = switch[1], intercepts = switch[2],
                        factor_variances = switch[3], ordinal_model = model)
      theta <- stats::setNames(rnorm(spec$n, sd = 0.3), spec$names)
      cuts <- spec$threshold_index[[2]]
      theta[as.vector(t(cuts))] <- rep(c(-1, 0, 1), nrow(cuts))
      grid <- .fmc_place(theta, spec, design, .quadrature_rule(21))
      score <- colSums(design$weights * .fmc_evaluate(theta, spec, design, grid)$scores)
      total <- function(point) {
        sum(design$weights * .fmc_evaluate(point, spec, design, grid, FALSE)$log_likelihood)
      }
      numeric_score <- vapply(seq_along(theta), function(j) {
        step <- 1e-5
        up <- theta
        down <- theta
        up[j] <- up[j] + step
        down[j] <- down[j] - step
        (total(up) - total(down)) / (2 * step)
      }, numeric(1))
      expect_equal(unname(score), numeric_score, tolerance = 1e-6)
    })
  }))
})

test_that("the analytic item Hessian is the derivative of the item gradient", {
  set.seed(4)
  n <- 120
  values <- cbind(rbinom(n, 1, 0.5) + 1, sample(1:4, n, TRUE), rpois(n, 1.5))
  design <- .fmc_design(values)
  invisible(lapply(c("adjacent", "cumulative"), function(model) {
    spec <- .fmc_spec(c("a", "b", "c"), c("binary", "ordinal", "count"), c(2, 4, NA), 2,
                      loadings = "varying", ordinal_model = model)
    theta <- stats::setNames(rnorm(spec$n, sd = 0.3), spec$names)
    cuts <- spec$threshold_index[[2]]
    theta[as.vector(t(cuts))] <- rep(c(-1, 0, 1), nrow(cuts))
    grid <- .fmc_place(theta, spec, design, .quadrature_rule(21))
    posterior <- .fmc_evaluate(theta, spec, design, grid, FALSE)$posterior
    lapply(1:3, function(item) {
      positions <- sort(unique(stats::na.omit(c(as.vector(spec$threshold_index[[item]]),
                                                spec$loading_index[, item]))))
      objective <- function(values, order = 2L) {
        .fmc_item_objective(values, positions, theta, item, spec, design, grid,
                            posterior, order)
      }
      at <- unname(theta[positions])
      numeric_hessian <- vapply(seq_along(at), function(j) {
        up <- at
        down <- at
        up[j] <- up[j] + 1e-5
        down[j] <- down[j] - 1e-5
        (objective(up)$gradient - objective(down)$gradient) / 2e-5
      }, numeric(length(at)))
      expect_equal(objective(at)$hessian, matrix(numeric_hessian, length(at)),
                   tolerance = 1e-6)
    })
  }))
})

test_that("each family's probabilities sum to one and a binary item is the same under every model", {
  linear <- matrix(seq(-3, 3, length.out = 12), 4, 3)
  sums <- lapply(c("adjacent", "cumulative"), function(model) {
    Reduce(`+`, lapply(1:4, function(category) {
      exp(.fmc_density("ordinal", model, rep(category, 4), linear, c(-1, 0.2, 1.5))$log_density)
    }))
  })
  expect_equal(sums[[1]], matrix(1, 4, 3))
  expect_equal(sums[[2]], matrix(1, 4, 3))
  binary <- .fmc_density("binary", "adjacent", c(1, 2, 2, 1), linear, 0.4)$log_density
  expect_equal(.fmc_cumulative_density(c(1, 2, 2, 1), linear, 0.4, 0L)$log_density, binary)
  expect_equal(.fmc_adjacent_density(c(1, 2, 2, 1), linear, 0.4, 0L)$log_density, binary)
  counts <- .fmc_density("count", "adjacent", c(0, 3, 1, 5), linear, 0.2)$log_density
  expect_equal(counts, matrix(stats::dpois(c(0, 3, 1, 5), exp(linear + 0.2), log = TRUE), 4, 3))
})

test_that("the marginal log likelihood equals adaptive integration by integrate()", {
  data <- fmc_sample(60)[paste0("u", 1:5)]
  spec <- .fmc_spec(names(data), rep("binary", 5), rep(2, 5), 2, loadings = "varying",
                    factor_variances = "varying")
  parameters <- list(pi = c(0.6, 0.4),
                     thresholds = lapply(1:5, function(item) matrix(c(-0.5, 0.7), 2, 1)),
                     loadings = rbind(c(1, 1.2, 0.8, 1.5, 0.6), c(1, 0.5, 1.4, 0.9, 1.1)),
                     means = c(0, 0), variances = c(1.5, 2.5))
  theta <- .fmc_pack(spec, parameters)
  values <- as.matrix(data) + 1
  ours <- .fmc_at(theta, spec, .fmc_design(values), .quadrature_rule(81),
                  scores = FALSE)$log_likelihood
  reference <- sum(vapply(seq_len(nrow(values)), function(row) {
    y <- values[row, ] - 1
    log(sum(vapply(1:2, function(profile) {
      parameters$pi[profile] * stats::integrate(function(f) {
        vapply(f, function(at) {
          p <- plogis(parameters$loadings[profile, ] * at - 0.7 * (profile == 2) +
                        0.5 * (profile == 1))
          prod(p^y * (1 - p)^(1 - y))
        }, numeric(1)) * stats::dnorm(f, 0, sqrt(parameters$variances[profile]))
      }, -Inf, Inf, rel.tol = 1e-12)$value
    }, numeric(1))))
  }, numeric(1)))
  expect_equal(ours, reference, tolerance = 1e-9)
})

test_that("a fit is invariant to the order of the profiles and of the indicators", {
  data <- fmc_sample()
  fit <- fmc_fit(data, loadings = "varying", factor_variances = "varying")
  spec <- fit$spec
  design <- .fmc_design(as.matrix(data) + 1)
  # The same parameters with the profiles swapped.
  parameters <- fit$parameters
  swapped <- .fmc_pack(spec, list(
    pi = rev(exp(parameters$log_pi)),
    thresholds = lapply(parameters$thresholds, function(block) block[2:1, , drop = FALSE]),
    loadings = parameters$loadings[2:1, ], means = rev(parameters$means),
    variances = rev(parameters$variances)))
  rule <- .quadrature_rule(fit$n_nodes)
  expect_true(fit$converged)
  expect_equal(.fmc_at(swapped, spec, design, rule, scores = FALSE)$log_likelihood,
               fit$log_likelihood, tolerance = 1e-8)
  reordered <- fmc_fit(data[rev(names(data))], loadings = "varying",
                       factor_variances = "varying")
  expect_equal(reordered$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
})

test_that("one profile is the two-parameter logistic IRT model", {
  skip_if_not_installed("mirt")
  data <- fmc_sample(300)
  fit <- quietly(fmm(data, names(data), n_profiles = 1, categorical = names(data),
                     n_starts = 1, n_screen = 2, seed = 1))
  reference <- mirt::mirt(data, 1, itemtype = "2PL", verbose = FALSE, quadpts = 121,
                          TOL = 1e-10, technical = list(NCYCLES = 5000))
  expect_equal(fit$log_likelihood, mirt::extract.mirt(reference, "logLik"), tolerance = 1e-6)
  expect_identical(fit$n_parameters, 12L)
})

test_that("with loadings of zero the likelihood is the latent class model's", {
  data <- fmc_sample(300)
  frame <- as.data.frame(lapply(data, factor))
  latent_class <- quietly(lca(frame, names(frame), n_classes = 2, n_starts = 5, seed = 1))
  responses <- get_results(latent_class, "responses")
  second <- subset(responses, category == "1")
  spec <- .fmc_spec(names(data), rep("binary", 6), rep(2, 6), 2, loadings = "varying")
  probabilities <- get_results(latent_class, "profile_probabilities")$probability
  theta <- .fmc_pack(spec, list(
    pi = probabilities,
    thresholds = lapply(names(data), function(item) {
      rows <- subset(second, indicator == item)
      matrix(-stats::qlogis(rows$probability[order(rows$profile)]), 2, 1)
    }),
    loadings = matrix(0, 2, 6), means = c(0, 0), variances = c(1, 1)))
  ours <- .fmc_at(theta, spec, .fmc_design(as.matrix(data) + 1), .quadrature_rule(21),
                  scores = FALSE)$log_likelihood
  expect_equal(ours, latent_class$log_likelihood, tolerance = 1e-8)
})

test_that("missing responses are integrated out", {
  data <- fmc_sample()
  data$u2[c(3, 9, 40)] <- NA
  expect_error(fmc_fit(data), class = "latents_bad_data")
  fit <- fmc_fit(data, missing = "fiml")
  expect_true(fit$converged)
  # Rows with a missing response have the likelihood of their observed ones.
  spec <- fit$spec
  complete <- fit$coefficients
  values <- as.matrix(data) + 1
  rule <- .quadrature_rule(fit$n_nodes)
  full <- .fmc_at(complete, spec, .fmc_design(values), rule, scores = FALSE)
  expect_equal(full$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
})

test_that("the tables are tidy data frames and the accessors agree", {
  fit <- fmc_fit(loadings = "varying", factor_variances = "varying")
  tables <- get_results(fit, "all")
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  expect_identical(as.data.frame(fit), get_results(fit, "coefficients"))
  expect_identical(nrow(get_results(fit, "coefficients")), fit$n_parameters)
  expect_true(fit$converged)
  expect_identical(fit$n_parameters, 1L + 12L + 10L + 2L)
  expect_equal(sum(get_results(fit, "profile_probabilities")$probability), 1)
  responses <- get_results(fit, "responses")
  expect_equal(as.vector(tapply(responses$probability,
                                 paste(responses$profile, responses$indicator), sum)),
               rep(1, 12))
  expect_equal(coef(fit), fit$coefficients)
  expect_identical(dim(vcov(fit)), c(25L, 25L))
  expect_identical(dim(vcov(fit, type = "robust")), c(25L, 25L))
  expect_s3_class(logLik(fit), "logLik")
  expect_output(print(fit), "Mixture IRT model")
  expect_output(print(summary(fit), rows = 2L), "Log likelihood")
  robust <- get_results(fit, "loadings", vcov_type = "robust")
  expect_false(isTRUE(all.equal(robust$standard_error,
                                get_results(fit, "loadings")$standard_error)))
})

test_that("the Rasch model has unit loadings and ordinal and count indicators fit", {
  data <- fmc_sample()
  rasch <- fmc_fit(data, loadings = "rasch", factor_variances = "varying")
  expect_true(all(get_results(rasch, "loadings")$loading == 1))
  expect_identical(rasch$n_parameters, 1L + 12L + 2L)
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(8)
  n <- 500
  profile <- rbinom(n, 1, 0.4) + 1L
  f <- rnorm(n)
  # Cumulative logits P(o > c) = plogis(lambda f - tau_c): a logistic latent
  # response cut at the profile's thresholds.
  ordinal <- function(load, cuts) {
    latent <- load * f + rlogis(n)
    1L + as.integer(rowSums(latent > cuts[profile, , drop = FALSE]))
  }
  mixed <- data.frame(
    o1 = ordinal(1.2, rbind(c(-1.5, 0, 1.5), c(-0.5, 1, 2.5))),
    o2 = ordinal(0.9, rbind(c(0, 1, 2), c(-2, -1, 0))),
    b1 = rbinom(n, 1, plogis(f + c(-1, 1)[profile])),
    b2 = rbinom(n, 1, plogis(0.8 * f + c(1, -1)[profile])),
    c1 = rpois(n, exp(c(0.2, 1)[profile] + 0.4 * f)))
  fit <- quietly(fmm(mixed, names(mixed), n_profiles = 2, categorical = c("b1", "b2"),
                     ordinal = c("o1", "o2"), count = "c1", ordinal_model = "cumulative",
                     seed = 2))
  expect_true(fit$converged)
  expect_identical(fit$n_parameters, 1L + 2L * (3L + 3L + 1L + 1L + 1L) + 5L)
  expect_setequal(names(get_results(fit, "all")), .fmc_tables(fit))
  expect_true(all(c("ordinal", "count_means", "intercepts") %in% .fmc_tables(fit)))
  ordinal_table <- get_results(fit, "ordinal")
  expect_equal(as.vector(tapply(ordinal_table$probability,
                                paste(ordinal_table$profile, ordinal_table$indicator), sum)),
               rep(1, 4))
})

test_that("a start whose thresholds meet is reported as unconverged, not as an error", {
  set.seed(8)
  n <- 300
  profile <- rbinom(n, 1, 0.5)
  f <- rnorm(n)
  thin <- data.frame(
    o1 = cut(f + profile + rnorm(n), c(-Inf, -0.5, 0.5, Inf), labels = FALSE),
    o2 = cut(0.8 * f - profile + rnorm(n), c(-Inf, 0, 1, Inf), labels = FALSE),
    b1 = rbinom(n, 1, plogis(f + profile)),
    c1 = rpois(n, exp(0.2 + 0.4 * f + 0.5 * profile)))
  fit <- quietly(fmm(thin, names(thin), n_profiles = 2, categorical = "b1",
                     ordinal = c("o1", "o2"), count = "c1", ordinal_model = "cumulative",
                     n_starts = 2, n_screen = 6, seed = 2))
  expect_s3_class(fit, "latents_fmm_categorical")
  expect_false(fit$converged)
  expect_error(vcov(fit), class = "latents_no_converge")
})

test_that("equal thresholds free the factor means of every profile but the first", {
  fit <- fmc_fit(fmc_sample(equal = TRUE), intercepts = "equal",
                 factor_variances = "varying")
  expect_true(fit$converged)
  means <- get_results(fit, "factor_means")
  expect_identical(means$mean[1], 0)
  expect_true(is.na(means$standard_error[1]))
  expect_false(is.na(means$standard_error[2]))
})

test_that("arguments the categorical model cannot take are refused by class", {
  data <- fmc_sample(100)
  vars <- names(data)
  refuse <- function(..., class = "latents_bad_argument") {
    expect_error(fmm(data, vars, n_profiles = 2, categorical = vars, ...), class = class)
  }
  # Several factors are a model since they are integrated out
  # (test-fmm-categorical-multi.R); no factor and Rasch loadings without
  # each factor's indicators stay refused.
  refuse(n_factors = 0)
  refuse(n_factors = 2, loadings = "rasch")
  refuse(variance_model = "varying")
  refuse(factor_variances = "zero")
  refuse(intercepts = "equal", loadings = "varying")
  refuse(acceleration = "none")
  refuse(n_screen = 1, n_starts = 3)
  expect_error(fmm(data, vars, categorical = "nope"), class = "latents_bad_argument")
  expect_error(fmm(data, vars, categorical = vars, ordinal = "u1"),
               class = "latents_bad_argument")
  expect_error(fmm(data, vars, loadings = "rasch"), class = "latents_bad_argument")
  wide <- data
  wide$u1 <- sample(1:3, nrow(wide), TRUE)
  expect_error(fmm(wide, vars, categorical = vars), class = "latents_bad_data")
  small <- data[c("u1", "u2")]
  expect_error(fmm(small, names(small), n_profiles = 2, categorical = names(small),
                   loadings = "varying"), class = "latents_unidentified")
  continuous <- data.frame(data, x = rnorm(100))
  expect_error(fmm(continuous, names(continuous), categorical = vars),
               class = "latents_bad_argument")
})

test_that("the categorical fit's object class is not mistaken for a condition", {
  fit <- fmc_fit()
  expect_s3_class(fit, "latents_fmm_categorical")
  expect_error(vcov(fit, type = "sandwich"), class = "latents_bad_argument")
})

# ---------------------------------------------------------------------------
# Profiles with the same parameters (the model with one profile fewer).

# A fit of `call()` climbed from the one-profile maximum repeated in every
# profile: the start a replicate takes from a fit's estimates.
fmc_from_one_profile <- function(one, call, logit = 0.4) {
  shell <- quietly(call(max_iter = 0))
  start <- coef(shell)
  start[] <- 0
  shared <- intersect(names(start), names(coef(one)))
  start[shared] <- coef(one)[shared]
  first <- grep("profile_1", names(coef(one)), value = TRUE)
  start[first] <- coef(one)[first]
  start[sub("profile_1", "profile_2", first)] <- coef(one)[first]
  start[["logit.profile_2"]] <- logit
  shell$coefficients <- start
  latents:::.latents_bootstrap_refit(shell, function() call())
}

test_that(".fmc_coincident() names the pairs of profiles that are the same", {
  parameters <- list(
    thresholds = list(matrix(c(0.5, 0.5 + 5e-4, 1.2), 3L, 1L), matrix(-1, 3L, 1L)),
    loadings = matrix(rep(c(1, 0.8), each = 3L), 3L, 2L), means = rep(0, 3L),
    variances = rep(1, 3L))
  expect_identical(latents:::.fmc_coincident(parameters), matrix(1:2, 1L, 2L))
  # A difference above the tolerance in any block tells two profiles apart.
  apart <- utils::modifyList(parameters, list(variances = c(1, 1.5, 1)))
  expect_identical(nrow(latents:::.fmc_coincident(apart)), 0L)
  expect_identical(nrow(latents:::.fmc_coincident(parameters, tolerance = 1e-4)), 0L)
  # Every pair of three profiles that are the same.
  all_same <- parameters
  all_same$thresholds <- list(matrix(0.5, 3L, 1L))
  expect_identical(latents:::.fmc_coincident(all_same), t(utils::combn(3L, 2L)))
  # One profile has no pair.
  one <- list(thresholds = list(matrix(0.5, 1L, 1L)), loadings = matrix(1, 1L, 1L),
              means = 0, variances = 1)
  expect_identical(dim(latents:::.fmc_coincident(one)), c(0L, 2L))
  expect_error(latents:::.fmc_coincident(parameters, tolerance = 0), "tolerance")
  # Several factors: loadings by factor, and a covariance matrix per profile.
  correlation <- function(r) matrix(c(1, r, r, 1), 2L)
  several <- list(thresholds = list(matrix(0.5, 2L, 1L)), loadings = array(1, c(2L, 2L, 2L)),
                  means = matrix(0, 2L, 2L), covariances = list(correlation(0.3), correlation(0.3)))
  expect_identical(latents:::.fmc_coincident(several), matrix(1:2, 1L, 2L))
  several$covariances <- list(correlation(0.3), correlation(0.5))
  expect_identical(nrow(latents:::.fmc_coincident(several)), 0L)
  several$covariances <- list(correlation(0.3), correlation(0.3))
  several$loadings[2L, 2L, 2L] <- 1.4
  expect_identical(nrow(latents:::.fmc_coincident(several)), 0L)
})

test_that("a climb that ends where two profiles are the same is reported, not passed as a fit", {
  data <- fmc_sample(n = 500)
  call <- function(n_profiles = 2, ...) {
    fmm(data, names(data), n_profiles = n_profiles, categorical = names(data),
        loadings = "equal", n_starts = 2, n_screen = 6, seed = 3, ...)
  }
  one <- quietly(call(n_profiles = 1))
  started <- NULL
  expect_warning(started <- fmc_from_one_profile(one, call),
                 class = "latents_coincident_profiles")
  expect_true(started$warm)
  fit <- started$fit
  # The warning is also a boundary warning, as an empty profile's is.
  expect_warning(fmc_from_one_profile(one, call), class = "latents_boundary")
  expect_true(fit$coincident_profiles)
  expect_identical(fit$coincident_pairs, matrix(1:2, 1L, 2L))
  expect_true(fit$boundary)
  expect_true(get_results(fit, "fit")$coincident_profiles)
  # The point is the one-profile maximum: the same likelihood, one profile's
  # parameters twice.
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(one)), tolerance = 1e-8)
  thresholds <- get_results(fit, "thresholds")
  expect_equal(thresholds$threshold[thresholds$profile == 1],
               thresholds$threshold[thresholds$profile == 2], tolerance = 1e-4)
  # No Wald inference: the proportions of the two are not determined.
  expect_error(vcov(fit), class = "latents_boundary_fit")
  coefficients <- get_results(fit, "coefficients")
  expect_true(all(is.na(coefficients$standard_error)))
  # No parameter is at the edge of its range: the two profiles are the same.
  expect_false(any(coefficients$boundary))
  expect_output(print(fit), "Profiles 1 and 2 have the same parameters")
})

test_that("a fit with distinct profiles is not flagged", {
  fit <- fmc_fit()
  expect_false(fit$coincident_profiles)
  expect_identical(dim(fit$coincident_pairs), c(0L, 2L))
  expect_false(get_results(fit, "fit")$coincident_profiles)
  expect_false(get_results(quietly(fmm(fmc_sample(200), paste0("u", 1:6), n_profiles = 1,
                                       categorical = paste0("u", 1:6), n_starts = 1,
                                       n_screen = 2, seed = 1)), "fit")$coincident_profiles)
})
