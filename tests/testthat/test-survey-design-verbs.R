# Sampling designs of mixture_regression(), lta() and fmm() (`strata`, `fpc`,
# `subpopulation`) and the subpopulation of multilpa(), lpa() and lca(). The
# design changes the sandwich only; its meat is
# sum_h (1 - f_h) n_h / (n_h - 1) sum_i (u_hi - ubar_h)(u_hi - ubar_h)', the
# units outside a subpopulation counted in n_h with a zero score. The
# comparisons with Mplus TYPE = COMPLEX and the survey package are in
# tests/equivalence/test-survey-design-verbs.R.

verbs_data <- function(seed = 21L) {
  withr::with_seed(seed, {
    n_clusters <- 30L
    sizes <- sample(6:12, n_clusters, replace = TRUE)
    cluster <- rep(seq_len(n_clusters), sizes)
    n <- length(cluster)
    class <- sample(1:2, n, replace = TRUE)
    x <- stats::rnorm(n)
    data.frame(cluster = cluster, stratum = rep(rep(c("a", "b", "c"), each = 10L), sizes),
               one = "all", fraction = rep(rep(c(0.1, 0.25, 0.5), each = 10L), sizes),
               inside = stats::runif(n) < 0.6, x = x,
               y = c(-1, 2)[class] + c(0.8, -0.4)[class] * x +
                 stats::rnorm(n_clusters, sd = 0.3)[cluster] + stats::rnorm(n, sd = 0.6),
               y1 = c(0, 2)[class] + stats::rnorm(n), y2 = c(0, 2)[class] + stats::rnorm(n))
  })
}

regression_fit <- function(data, ...) {
  mixture_regression(y ~ x, data, n_classes = 2, id = "cluster", n_starts = 5, seed = 1,
                     tol = 1e-12, ...)
}

test_that("one stratum is the cluster sandwich of a regression mixture, and the estimates stay", {
  data <- verbs_data()
  plain <- regression_fit(data, vcov_type = "robust")
  one <- regression_fit(data, strata = "one")
  stratified <- regression_fit(data, strata = "stratum", fpc = "fraction")
  expect_identical(coef(one), coef(plain))
  expect_identical(coef(stratified), coef(plain))
  expect_equal(vcov(one), vcov(plain), tolerance = 1e-8)
  expect_identical(stratified$inference$vcov_type, "robust")
  expect_false(isTRUE(all.equal(vcov(stratified), vcov(plain), tolerance = 1e-3)))
  expect_output(print(stratified), "Sampling design: 3 strata")
})

test_that("a common sampling fraction scales a regression mixture's variance by 1 - f", {
  data <- verbs_data()
  data$half <- 0.5
  base <- regression_fit(data, strata = "stratum")
  halved <- regression_fit(data, strata = "stratum", fpc = "half")
  expect_equal(vcov(halved), 0.5 * vcov(base), tolerance = 1e-10)
})

test_that("a regression mixture's design refuses what it does not define, by class", {
  data <- verbs_data()
  expect_error(regression_fit(data, strata = "stratum", vcov_type = "observed"),
               class = "latents_bad_argument")
  expect_error(regression_fit(data, strata = "nowhere"), class = "latents_bad_argument")
  expect_error(regression_fit(data, strata = "stratum", constraints = "x@0"),
               class = "latents_bad_argument")
  expect_error(vcov(regression_fit(data, strata = "stratum"), type = "observed"),
               class = "latents_bad_argument")
  data$mixed <- as.character(seq_len(nrow(data)) %% 2L)
  expect_error(regression_fit(data, strata = "mixed"), class = "latents_bad_argument")
  expect_error(regression_fit(data, subpopulation = "x"), class = "latents_bad_argument")
})

test_that("a subpopulation is fitted from its rows and keeps every unit in the design", {
  data <- verbs_data()
  inside <- subset(data, inside)
  domain <- regression_fit(data, strata = "stratum", subpopulation = "inside")
  alone <- regression_fit(inside, strata = "stratum")
  expect_equal(coef(domain), coef(alone), tolerance = 1e-10)
  expect_identical(domain$design$sizes, c(a = 10L, b = 10L, c = 10L))
  # A stratum loses a whole cluster to the subpopulation: the fit of the
  # subset alone counts nine clusters there, the domain fit all ten.
  data$inside[data$cluster == 1L] <- FALSE
  domain <- regression_fit(data, strata = "stratum", subpopulation = "inside")
  alone <- regression_fit(subset(data, inside), strata = "stratum")
  expect_equal(coef(domain), coef(alone), tolerance = 1e-10)
  expect_identical(unname(alone$design$sizes[["a"]]), 9L)
  expect_identical(unname(domain$design$sizes[["a"]]), 10L)
  expect_false(isTRUE(all.equal(vcov(domain), vcov(alone), tolerance = 1e-6)))
  # The meat by hand: the absent cluster is a zero score among ten.
  scores <- matrix(c(1, 2, 4, -1, 0, 3), 3L)
  design <- structure(list(stratum = rep("a", 3L), fraction = c(a = 0),
                           sizes = c(a = 4L)), class = "latents_survey_design")
  padded <- rbind(scores, 0)
  expect_equal(.latents_design_meat(scores, design),
               4 / 3 * crossprod(sweep(padded, 2L, colMeans(padded))), tolerance = 1e-12)
})

test_that("multilpa() takes a subpopulation, alone and in an enumeration", {
  data <- verbs_data()
  fit <- lpa(data, c("y1", "y2"), 2, model = "VVI", n_starts = 3, seed = 1, tol = 1e-10,
             strata = "stratum", subpopulation = "inside")
  alone <- lpa(subset(data, inside), c("y1", "y2"), 2, model = "VVI", n_starts = 3, seed = 1,
               tol = 1e-10, strata = "stratum")
  expect_equal(coef(fit), coef(alone), tolerance = 1e-10)
  expect_identical(sum(fit$design$sizes), nrow(data))
  expect_output(print(fit), "subpopulation \\(`inside`\\)")
  expect_true(all(is.finite(parameter_inference(fit)$standard_error)))
  expect_error(lpa(data, c("y1", "y2"), 2, subpopulation = "stratum"),
               class = "latents_bad_argument")
  grid <- enumerate_classes(data, c("y1", "y2"), id = "cluster", n_profiles = 1:2,
                            n_group_classes = 1, model = "VVI", strata = "stratum",
                            subpopulation = "inside", n_starts = 3, seed = 1, tol = 1e-10)
  candidate <- get_candidate(grid, "profiles2_groups1")
  expect_identical(candidate$design$sizes, c(a = 10L, b = 10L, c = 10L))
  expect_identical(candidate$design$subpopulation, "inside")
})

transition_data <- function(seed = 5L) {
  withr::with_seed(seed, {
    n <- 240L
    first <- sample(1:2, n, replace = TRUE)
    second <- ifelse(stats::runif(n) < 0.8, first, 3L - first)
    data <- data.frame(id = rep(seq_len(n), 2L), time = rep(1:2, each = n),
                       stratum = rep(rep(c("a", "b", "c"), each = 80L), 2L), one = "all",
                       school = rep(rep(seq_len(24L), each = 10L), 2L),
                       weight = rep(stats::runif(n, 0.5, 2), 2L),
                       inside = rep(stats::runif(n) < 0.7, 2L))
    data$y1 <- c(c(0, 2)[first], c(0, 2)[second]) + stats::rnorm(2L * n)
    data$y2 <- c(c(0, 2)[first], c(0, 2)[second]) + stats::rnorm(2L * n)
    data
  })
}

transition_fit <- function(data, ...) {
  lta(data, c("y1", "y2"), id = "id", n_profiles = 2, time = "time", n_starts = 3,
      seed = 1, ...)
}

test_that("one stratum is the sandwich of a transition fit in each engine", {
  data <- transition_data()
  errors <- \(fit, ...) parameter_inference(fit, ...)$standard_error
  expect_equal(errors(transition_fit(data, strata = "one")),
               errors(transition_fit(data), vcov_type = "robust"), tolerance = 1e-8)
  expect_equal(errors(transition_fit(data, weights = "weight", strata = "one")),
               errors(transition_fit(data, weights = "weight")), tolerance = 1e-8)
  expect_equal(errors(transition_fit(data, cluster = "school", strata = "one")),
               errors(transition_fit(data, cluster = "school"), vcov_type = "robust"),
               tolerance = 1e-8)
})

test_that("a transition fit's design leaves the estimates, counts its units and refuses by class", {
  data <- transition_data()
  plain <- transition_fit(data)
  stratified <- transition_fit(data, strata = "stratum")
  expect_identical(coef(stratified), coef(plain))
  expect_identical(stratified$design$sizes, c(a = 80L, b = 80L, c = 80L))
  schools <- transition_fit(data, cluster = "school", strata = "stratum")
  expect_identical(schools$design$sizes, c(a = 8L, b = 8L, c = 8L))
  domain <- transition_fit(data, strata = "stratum", subpopulation = "inside")
  expect_identical(sum(domain$design$sizes), 240L)
  expect_lt(domain$n_groups, 240L)
  expect_true(all(is.finite(parameter_inference(domain)$standard_error)))
  expect_error(parameter_inference(stratified, vcov_type = "observed"),
               class = "latents_bad_argument")
  expect_error(parameter_inference(stratified, method = "bootstrap", iter = 2),
               class = "latents_bad_argument")
  expect_error(transition_fit(data, strata = "stratum", random_intercept = TRUE),
               class = "latents_bad_argument")
})

factor_data <- function(seed = 9L) {
  withr::with_seed(seed, {
    n <- 300L
    score <- stats::rnorm(n)
    profile <- sample(1:2, n, replace = TRUE)
    data <- as.data.frame(vapply(1:5, \(j) c(0, 1.5)[profile] + 0.7 * score +
                                   stats::rnorm(n, sd = 0.6), numeric(n)))
    names(data) <- paste0("v", 1:5)
    binary <- as.data.frame(vapply(1:5, \(j) as.integer(0.9 * score + stats::rlogis(n) > 0),
                                   integer(n)))
    names(binary) <- paste0("u", 1:5)
    cbind(data, binary, stratum = rep(c("a", "b", "c"), each = 100L), one = "all",
          inside = stats::runif(n) < 0.7, z = stats::rnorm(n))
  })
}

test_that("one stratum is the sandwich of each factor mixture, and strata change it", {
  data <- factor_data()
  continuous <- paste0("v", 1:5)
  binary <- paste0("u", 1:5)
  plain <- fmm(data, continuous, 2, n_starts = 5, seed = 1)
  one <- fmm(data, continuous, 2, n_starts = 5, seed = 1, strata = "one")
  stratified <- fmm(data, continuous, 2, n_starts = 5, seed = 1, strata = "stratum")
  expect_identical(coef(one), coef(plain))
  expect_equal(parameter_inference(one)$standard_error,
               parameter_inference(plain, vcov_type = "robust")$standard_error,
               tolerance = 1e-8)
  expect_true(all(is.finite(parameter_inference(stratified)$standard_error)))
  n <- nrow(data)
  items <- fmm(data, binary, 1, categorical = binary, seed = 1)
  items_one <- fmm(data, binary, 1, categorical = binary, seed = 1, strata = "one")
  expect_equal(vcov(items_one), vcov(items, type = "robust"), tolerance = 1e-8)
  expect_error(vcov(items_one, type = "observed"), class = "latents_bad_argument")
  domain <- fmm(data, binary, 1, categorical = binary, seed = 1, strata = "stratum",
                subpopulation = "inside")
  expect_identical(sum(domain$survey_design$sizes), n)
  expect_true(all(is.finite(diag(vcov(domain)))))
  structural <- fmm(data, continuous, 2, profile_covariates = "z", n_starts = 5, seed = 1)
  structural_one <- fmm(data, continuous, 2, profile_covariates = "z", n_starts = 5,
                        seed = 1, strata = "one")
  # A structural fit's own sandwich is Mplus's MLR, without n / (n - 1); the
  # design's meat has the factor within each stratum.
  expect_equal(vcov(structural_one),
               (if (isTRUE(structural$finite_sample)) 1 else n / (n - 1)) *
                 vcov(structural, type = "robust"), tolerance = 1e-8)
  expect_error(fmm(data, continuous, 2, strata = "stratum", rotation = "varimax"),
               class = "latents_bad_argument")
})

replicate_data <- function(seed = 31L) {
  withr::with_seed(seed, {
    n <- 60L
    class <- sample(1:2, n, replace = TRUE)
    data <- data.frame(y1 = c(0, 3)[class] + stats::rnorm(n), y2 = c(0, 3)[class] + stats::rnorm(n),
                       w = stats::runif(n, 0.5, 2))
    # Delete-one jackknife weights: the unit's weight zero, the others' raised.
    replicates <- vapply(seq_len(n), \(i) ifelse(seq_len(n) == i, 0, data$w * n / (n - 1)),
                         numeric(n))
    colnames(replicates) <- sprintf("rw%02d", seq_len(n))
    cbind(data, replicates)
  })
}

test_that("replicate weights give the replicate covariance of the estimates", {
  data <- replicate_data()
  columns <- grep("^rw", names(data), value = TRUE)
  n <- length(columns)
  one <- lpa(data, c("y1", "y2"), 1, model = "VVI", weights = "w",
             replicate_weights = columns, replicate_scale = (n - 1) / n)
  table <- parameter_inference(one)
  expect_identical(attr(table, "vcov_type"), "replicate")
  # One class: the mean is the weighted mean, and its jackknife variance is
  # computed here from the weighted means without each unit.
  weighted <- \(w) c(sum(w * data$y1), sum(w * data$y2)) / sum(w)
  full <- weighted(data$w)
  deleted <- vapply(columns, \(column) weighted(data[[column]]), numeric(2))
  by_hand <- sqrt((n - 1) / n * rowSums((deleted - full)^2))
  expect_equal(subset(table, parameter == "mean")$standard_error, by_hand, tolerance = 1e-6)
  expect_output(print(one), "60 sets of replicate weights")
  # Two classes: estimates unchanged, every replicate matched to the fit.
  plain <- lpa(data, c("y1", "y2"), 2, model = "VVI", weights = "w", n_starts = 3, seed = 1)
  two <- lpa(data, c("y1", "y2"), 2, model = "VVI", weights = "w", n_starts = 3, seed = 1,
             replicate_weights = columns, replicate_scale = (n - 1) / n)
  expect_identical(coef(two), coef(plain))
  replicates <- two$design$replicates
  expect_identical(dim(replicates), c(n, length(.multilpa_coefficients(two, "natural"))))
  expect_lt(max(abs(sweep(replicates, 2L, .multilpa_coefficients(two, "natural")))), 1)
  errors <- parameter_inference(two)
  robust <- parameter_inference(plain)
  means <- errors$parameter == "mean"
  expect_equal(errors$standard_error[means], robust$standard_error[means], tolerance = 0.25)
  # The scale multiplies the variance.
  doubled <- lpa(data, c("y1", "y2"), 1, model = "VVI", weights = "w",
                 replicate_weights = columns, replicate_scale = 2 * (n - 1) / n)
  expect_equal(parameter_inference(doubled)$standard_error, sqrt(2) * table$standard_error,
               tolerance = 1e-12)
})

test_that("replicate weights are refused without what they need, by class", {
  data <- replicate_data()
  columns <- grep("^rw", names(data), value = TRUE)
  fit <- \(...) lpa(data, c("y1", "y2"), 1, model = "VVI", ...)
  expect_error(fit(weights = "w", replicate_weights = columns),
               class = "latents_bad_argument")
  expect_error(fit(replicate_weights = columns, replicate_scale = 1),
               class = "latents_bad_argument")
  expect_error(fit(weights = "w", replicate_weights = "nowhere", replicate_scale = 1),
               class = "latents_bad_argument")
  expect_error(fit(weights = "w", replicate_weights = columns, replicate_scale = -1),
               class = "latents_bad_argument")
  data$stratum <- rep(c("a", "b"), 30L)
  expect_error(lpa(data, c("y1", "y2"), 1, weights = "w", strata = "stratum",
                   replicate_weights = columns, replicate_scale = 1),
               class = "latents_bad_argument")
  replicated <- fit(weights = "w", replicate_weights = columns, replicate_scale = 59 / 60)
  expect_error(parameter_inference(replicated, method = "bootstrap", iter = 2),
               class = "latents_bad_argument")
})
