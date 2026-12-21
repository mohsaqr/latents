# fmm(cluster =): two-level factor mixtures (R/factor-mixture-twolevel.R).

two_level_data <- function(n_clusters = 60, size = 12, seed = 3) withr::with_seed(seed, {
  cluster <- rep(seq_len(n_clusters), each = size)
  kind <- stats::rbinom(n_clusters, 1, 0.5)[cluster]
  # The share of the second profile differs between the clusters.
  share <- stats::plogis(stats::rnorm(n_clusters, -0.4, 1.3))[cluster]
  profile <- stats::rbinom(length(cluster), 1, share)
  factor <- stats::rnorm(length(cluster))
  level <- stats::rnorm(n_clusters, sd = 0.6)[cluster]
  noise <- \() stats::rnorm(length(cluster), sd = 0.5)
  answer <- \(x) stats::rbinom(length(cluster), 1, stats::plogis(x))
  data.frame(
    school = paste0("s", cluster), kind, profile,
    y1 = 3 * profile + level + 0.6 * factor + noise(),
    y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
    y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise(),
    u1 = answer(factor + 3 * profile - 1.5), u2 = answer(factor + 3 * profile - 1.5),
    u3 = answer(factor - 3 * profile + 1.5), u4 = answer(factor + 2 * kind - 1),
    u5 = answer(factor + 2 * kind - 1), u6 = answer(factor - 2 * kind + 1))
})
frame <- two_level_data()
y <- c("y1", "y2", "y3")
u <- paste0("u", 1:6)
by_factor <- fmm(frame, y, n_profiles = 2, intercepts = "equal", cluster = "school",
                 n_starts = 4, seed = 1)
by_class <- fmm(frame, u, n_profiles = 2, categorical = u, cluster = "school",
                n_group_classes = 2, n_starts = 8, seed = 1)

test_that("the scores are the derivative of the likelihood in every design", {
  check <- function(vars, family, ...) {
    spec <- .ftl_spec(vars, family, ...)
    values <- as.matrix(frame[vars])
    values[cbind(1:10, rep(1:2, 5))] <- NA
    data <- .ftl_data(values, match(frame$school, unique(frame$school)), family)
    rules <- lapply(c(person = 21, factor = 21, logit = 11), .ftl_rule)
    theta <- withr::with_seed(5, .ftl_start(spec, data) + stats::rnorm(spec$n, sd = 0.1))
    exact <- colSums(.ftl_evaluate(spec, theta, data, rules, scores = TRUE)$scores)
    numeric <- vapply(seq_len(spec$n), \(j) {
      step <- replace(numeric(spec$n), j, 1e-5)
      (.ftl_evaluate(spec, theta + step, data, rules)$value -
         .ftl_evaluate(spec, theta - step, data, rules)$value) / 2e-5
    }, numeric(1))
    expect_equal(unname(exact), numeric, tolerance = 1e-6)
  }
  check(y, "gaussian", 2, 1, "equal", "equal")
  check(y, "gaussian", 3, 1, "varying", "varying")
  check(y, "gaussian", 1, 1, "varying", "equal")
  check(y, "gaussian", 2, 3, "varying", "varying")
  check(u, "binary", 2, 2, "varying", "varying")
})

test_that("the likelihood of a cluster factor is the double integral it stands for", {
  parts <- .ftl_unpack(by_factor$spec, coef(by_factor))
  school <- as.matrix(frame[frame$school == "s1", y])
  given <- function(b, v) {
    prior <- exp(.ftl_log_prior(parts, v))
    by_profile <- vapply(1:2, \(k) {
      centre <- parts$nu[k, 1, ] + parts$between * (parts$alpha[k] + b)
      covariance <- parts$psi[k] * tcrossprod(parts$within) + diag(parts$theta)
      apart <- sweep(school, 2, centre)
      exp(-0.5 * (rowSums((apart %*% solve(covariance)) * apart) +
                    log(det(2 * pi * covariance))))
    }, numeric(nrow(school)))
    prod(by_profile %*% prior)
  }
  inner <- \(v) stats::integrate(Vectorize(\(b) given(b, v) * stats::dnorm(b, sd = parts$sd)),
                                 -6 * parts$sd, 6 * parts$sd, rel.tol = 1e-9)$value
  direct <- stats::integrate(Vectorize(\(v) inner(v) * stats::dnorm(v)), -7, 7,
                             rel.tol = 1e-9)$value
  evaluated <- .ftl_evaluate(by_factor$spec, by_factor$theta, by_factor$data, by_factor$rules)
  first <- match("s1", by_factor$cluster_values)
  own <- nrow(school) * sum(log(by_factor$data$scale))
  expect_equal(evaluated$cluster[[first]] - own, log(direct), tolerance = 1e-6)
})

test_that("the fits recover the design and converge", {
  expect_true(by_factor$converged && by_class$converged)
  expect_identical(attr(logLik(by_factor), "df"), 15L)
  expect_identical(attr(logLik(by_class), "df"), 32L)
  assigned <- get_results(by_factor, "assignments")
  agreement <- mean((assigned$profile == 2) == (frame$profile == 1))
  expect_gt(max(agreement, 1 - agreement), 0.9)
  clusters <- get_results(by_class, "clusters")
  kinds <- frame$kind[match(clusters$school, frame$school)]
  agreement <- mean((clusters$group_class == 2) == (kinds == 1))
  expect_gt(max(agreement, 1 - agreement), 0.9)
})

test_that("the fit does not depend on the units of the indicators or the row order", {
  moved <- frame
  moved$y1 <- 10 * frame$y1 + 50
  moved <- moved[rev(seq_len(nrow(moved))), ]
  other <- fmm(moved, y, n_profiles = 2, intercepts = "equal", cluster = "school",
               n_starts = 4, seed = 2)
  expect_equal(as.numeric(logLik(other)), as.numeric(logLik(by_factor)) - nrow(frame) * log(10),
               tolerance = 1e-7)
  unique_variance <- \(fit) get_results(fit, "unique_variances")$variance
  expect_equal(unique_variance(other), unique_variance(by_factor) * c(100, 1, 1),
               tolerance = 1e-4)
})

test_that("the tables, the methods and the comparison work", {
  expect_identical(names(get_results(by_factor, "all")), .ftl_tables(by_factor))
  expect_identical(names(get_results(by_class, "all")), .ftl_tables(by_class))
  shares <- get_results(by_class, "group_classes")
  expect_equal(sum(shares$probability), 1)
  expect_equal(sum(shares$expected_size), 60)
  expect_identical(nrow(get_results(by_class, "responses")), 24L)
  expect_identical(nrow(as.data.frame(by_factor)), 15L)
  expect_true(all(is.finite(vcov(by_factor))))
  expect_identical(nobs(by_factor), 720L)
  expect_output(print(by_factor), "a cluster factor")
  expect_output(print(summary(by_class)), "2 classes of clusters")
  expect_s3_class(plot(by_factor), "ggplot")
  expect_s3_class(plot(by_class), "ggplot")
  free <- fmm(frame, y, n_profiles = 2, cluster = "school", n_starts = 4, seed = 1)
  expect_gte(as.numeric(logLik(free)), as.numeric(logLik(by_factor)) - 1e-6)
  table <- compare_models(equal = by_factor, free = free)
  expect_identical(table$n_parameters, c(15L, 17L))
  expect_error(compare_models(by_factor, by_class), class = "latents_incomparable_models")
  # A draw: the fitted persons' clusters, the indicators and the profiles.
  drawn <- simulate(by_factor, seed = 1)
  expect_named(drawn, c("sim", "school", y, "true_class"))
  expect_identical(nrow(drawn), 720L)
})

test_that("missing answers are refused, or used under missing = \"fiml\"", {
  holes <- frame
  holes$u1[1:20] <- NA
  expect_error(fmm(holes, u, categorical = u, cluster = "school", n_group_classes = 2),
               class = "latents_bad_data")
  fit <- fmm(holes, u, categorical = u, cluster = "school", n_group_classes = 2,
             n_starts = 8, seed = 1, missing = "fiml")
  expect_true(fit$converged)
  expect_gt(as.numeric(logLik(fit)), as.numeric(logLik(by_class)))
})

test_that("what the model does not take is refused", {
  bad <- function(...) {
    expect_error(fmm(frame, y, cluster = "school", ...), class = "latents_bad_argument")
  }
  bad(loadings = "varying")
  bad(variance_model = "varying")
  bad(factor_variances = "zero")
  bad(n_factors = 2)
  bad(profile_covariates = "kind")
  bad(rotation = "varimax")
  bad(intercepts = "equal", n_group_classes = 2)
  bad(n_group_classes = 1.5)
  bad(search = "emEM")
  expect_error(fmm(frame, y, n_group_classes = 2), class = "latents_bad_argument")
  expect_error(fmm(frame, u, categorical = u, cluster = "school"),
               class = "latents_bad_argument")
  expect_error(fmm(frame, y, cluster = "y1"), class = "latents_bad_argument")
  alone <- transform(frame, person = seq_len(nrow(frame)))
  expect_error(fmm(alone, y, cluster = "person"), class = "latents_bad_data")
})
