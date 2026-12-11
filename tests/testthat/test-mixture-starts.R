# The start search of mixture_regression() and its growth mixtures
# (`search =`, 1.4.20): the informed starts beside the random ones. The
# search "random" is the search of 1.4.17 and reproduces its fits (values
# below were fitted with 1.4.17, 8f60b1c9); the default search runs those
# starts unchanged, adds informed ones screened on their own, and can only
# end higher. The comparison with Mplus and Latent GOLD on a case where it
# does is in equivalence/test-mplus-ug-ordinal.R (lcga-x); the simulation of
# old against new is equivalence/mixture-starts/.
skip_on_cran()

starts_data <- function() {
  latents:::.mixture_with_seed(42, {
    n <- 240
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- ifelse(stats::runif(n) < stats::plogis(z), 1L, 2L)
    gauss <- data.frame(y = c(0, 1)[class] + c(0.6, -0.4)[class] * x +
                          stats::rnorm(n, sd = 0.7), x = x, z = z)
    persons <- 120
    panel <- data.frame(id = rep(seq_len(persons), each = 4), time = rep(0:3, persons))
    person_class <- sample.int(2L, persons, replace = TRUE)
    level <- c(0, 1.2)[person_class] + stats::rnorm(persons, sd = 0.4)
    panel$y <- level[panel$id] + c(0.3, -0.3)[person_class][panel$id] * panel$time +
      stats::rnorm(nrow(panel), sd = 0.6)
    panel$u <- cut(panel$y, c(-Inf, 0, 1, Inf), labels = FALSE)
    list(gauss = gauss, panel = panel)
  })
}

# Plain EM (`acceleration = "none"`), the EM of the releases these values
# come from.
starts_fits <- function(search) {
  data <- starts_data()
  list(
    gaussian = mixture_regression(y ~ x, data = data$gauss, n_classes = 2, membership = ~ z,
                                  n_starts = 4, seed = 3, vcov_type = "none", search = search,
                                  acceleration = "none"),
    ordinal = mixture_regression(u ~ time, data = data$panel, n_classes = 2, family = "ordinal",
                                 id = "id", class_level = "group", n_starts = 4, seed = 3,
                                 vcov_type = "none", search = search,
                                 acceleration = "none"),
    growth = mixture_regression(y ~ time, data = data$panel, n_classes = 2, id = "id",
                                class_level = "group", random = ~ 1, n_starts = 3, seed = 3,
                                vcov_type = "none", search = search))
}

test_that("search = \"random\" reproduces the fits of 1.4.17", {
  fits <- starts_fits("random")
  # Fitted with 1.4.17 (no `search` argument) on these data and settings.
  expect_equal(fits$gaussian$log_likelihood, -303.6294231012, tolerance = 1e-10)
  expect_equal(unname(coef(fits$gaussian)[c("coefficient.class_1.x", "membership.class_2.z")]),
               c(0.5495887, -0.8330538), tolerance = 1e-6)
  expect_equal(fits$ordinal$log_likelihood, -485.9013019689, tolerance = 1e-10)
  expect_equal(unname(coef(fits$ordinal)[c("coefficient.class_1.time",
                                           "coefficient.class_2.time")]),
               c(0.0761020, 0.3141535), tolerance = 1e-6)
  expect_equal(fits$growth$log_likelihood, -540.2486547721, tolerance = 1e-10)
  expect_equal(unname(coef(fits$growth)[c("coefficient.class_1.time",
                                          "coefficient.class_2.time")]),
               c(0.2553678, -0.2882908), tolerance = 1e-6)
  expect_identical(fits$gaussian$starts$kind, c("residuals", rep("random", 4)))
  expect_identical(fits$growth$starts$kind,
                   c("residuals", rep("random", 3), "trajectories"))
  expect_identical(fits$gaussian$settings$search, "random")
})

test_that("the default search runs the random search unchanged and adds informed starts", {
  random <- starts_fits("random")
  informed <- starts_fits("informed")
  invisible(lapply(names(random), function(name) {
    old <- random[[name]]$starts
    new <- informed[[name]]$starts
    # Invariant: the starts of the random search, their screening and their
    # results are the first rows of the default search's table.
    columns <- c("kind", "log_likelihood", "converged", "iterations", "stage", "degenerate")
    expect_identical(new[seq_len(nrow(old)), columns], old[columns])
    expect_identical(sum(new$kind == "informed"),
                     as.integer(ceiling(random[[name]]$settings$n_starts / 2)))
    expect_gte(informed[[name]]$log_likelihood, random[[name]]$log_likelihood - 1e-10)
    # The same maximum is the same reported fit: a tie keeps the earlier start.
    expect_identical(coef(informed[[name]]), coef(random[[name]]))
  }))
  expect_identical(informed$growth$starts$kind,
                   c("residuals", rep("random", 3), "trajectories", rep("informed", 2)))
  expect_identical(informed$gaussian$settings$search, "informed")
})

test_that("the informed starts reach the maximum random partitions miss", {
  # The lcga-x data of equivalence/mplus-ug-ordinal/make-data.R (seed 810):
  # three ordinal latent class growth classes with shared thresholds, whose
  # membership and trajectories depend on x. Mplus and Latent GOLD reach
  # -2626.4129; every random start (300 tried) stops at -2628.734.
  long <- latents:::.mixture_with_seed(810, {
    n <- 600L
    x <- round(stats::rnorm(n), 3)
    logits <- cbind(0, -0.2 + 0.8 * x, -0.6 - 0.7 * x)
    probabilities <- exp(logits) / rowSums(exp(logits))
    class <- apply(probabilities, 1L, function(p) sample.int(3L, 1L, prob = p))
    eta <- outer(c(0, 1.5, -1)[class] + 0.4 * x, rep(1, 4)) +
      outer(c(0.1, 0.8, -0.5)[class] + 0.2 * x, 0:3)
    latent <- eta + matrix(stats::rlogis(n * 4L), n, 4L)
    data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n), x = rep(x, each = 4L),
               u = as.vector(t(latent > -1) + t(latent > 0.5) + t(latent > 2)))
  })
  fit_with <- function(search) {
    mixture_regression(u ~ time + x + x:time, data = long, n_classes = 3, family = "ordinal",
                       id = "id", class_level = "group", common = ~ x + x:time,
                       membership = ~ x, thresholds = "equal", n_starts = 2, seed = 1,
                       vcov_type = "none", search = search)
  }
  random <- fit_with("random")
  informed <- fit_with("informed")
  expect_equal(random$log_likelihood, -2628.734, tolerance = 1e-3 / 2628.734)
  expect_equal(informed$log_likelihood, -2626.4129, tolerance = 1e-3 / 2626.4129)
  expect_identical(informed$starts$kind[informed$starts$selected], "informed")
})

test_that("the informed starts draw on their own stream", {
  data <- starts_data()
  fit_after <- function(search) {
    set.seed(7)
    fit <- mixture_regression(y ~ x, data = data$gauss, n_classes = 2, n_starts = 3,
                              vcov_type = "none", search = search)
    list(state = .Random.seed, fit = fit)
  }
  random <- fit_after("random")
  informed <- fit_after("informed")
  # Without `seed`, the caller's stream moves as far as the random search
  # moves it: the informed draws leave no trace in it.
  expect_identical(informed$state, random$state)
  expect_identical(informed$fit$starts$log_likelihood[1:4], random$fit$starts$log_likelihood)
  # With `seed`, the fit is deterministic.
  again <- mixture_regression(y ~ x, data = data$gauss, n_classes = 2, n_starts = 3, seed = 9,
                              vcov_type = "none")
  once <- mixture_regression(y ~ x, data = data$gauss, n_classes = 2, n_starts = 3, seed = 9,
                             vcov_type = "none")
  expect_identical(again$starts, once$starts)
  expect_identical(coef(again), coef(once))
})

test_that("informed features: a person's own level and slope, and the covariates", {
  data <- starts_data()
  fit <- mixture_regression(y ~ time, data = data$panel, n_classes = 2, id = "id",
                            class_level = "group", n_starts = 1, seed = 1, vcov_type = "none")
  features <- latents:::.mixture_informed_features(fit$spec)
  expect_identical(dim(features), c(120L, 2L))
  # Formula: each person's least-squares line, standardized over persons.
  person <- subset(data$panel, id == 5)
  line <- unname(stats::coef(stats::lm(y ~ time, data = person)))
  coefficients <- t(vapply(split(data$panel, data$panel$id), function(rows) {
    unname(stats::coef(stats::lm(y ~ time, data = rows)))
  }, numeric(2)))
  expected <- scale(coefficients)
  expect_equal(unname(features), unname(expected[, 1:2]), tolerance = 1e-10)
  expect_equal(unname(coefficients[5, ]), line, tolerance = 1e-12)
  # A membership covariate is one more standardized column; a row-level fit
  # clusters its residual from the pooled regression.
  rows <- mixture_regression(y ~ x, data = data$gauss, n_classes = 2, membership = ~ z,
                             n_starts = 1, seed = 1, vcov_type = "none")
  row_features <- latents:::.mixture_informed_features(rows$spec)
  expect_identical(dim(row_features), c(240L, 2L))
  expect_equal(row_features[, 2L], as.vector(scale(data$gauss$z)), tolerance = 1e-12)
  expect_equal(colMeans(row_features), c(0, 0), tolerance = 1e-12)
})

test_that("an informed start is reported only for a higher maximum", {
  pick <- function(log_likelihood, informed, converged = rep(TRUE, length(log_likelihood))) {
    latents:::.mixture_pick_start(log_likelihood, converged, seq_along(log_likelihood),
                                  informed, "likelihood", tie = 1e-9, tolerance = 1e-3)
  }
  informed <- c(FALSE, FALSE, TRUE, TRUE)
  # The same maximum within the replication tolerance: the original start.
  expect_identical(pick(c(-10, -10.5, -9.9995, -11), informed), 1L)
  # A higher maximum: the informed start.
  expect_identical(pick(c(-10, -10.5, -9.5, -11), informed), 3L)
  # An original start best: as before.
  expect_identical(pick(c(-9, -10.5, -9.5, -11), informed), 1L)
  # Property: the reported value is never below the best original start.
  values <- latents:::.mixture_with_seed(4, replicate(50, stats::rnorm(4), simplify = FALSE))
  reported <- vapply(values, function(v) v[[pick(v, informed)]] - max(v[1:2]), numeric(1))
  expect_true(all(reported >= 0))
})

test_that("an unknown search is refused by class", {
  data <- starts_data()
  expect_error(mixture_regression(y ~ x, data = data$gauss, n_classes = 2, search = "kmeans"),
               class = "latents_bad_argument")
})

test_that("a growth refit repeats the search the fit recorded", {
  fits <- starts_fits("random")
  arguments <- latents:::.growth_refit_arguments(fits$growth, NULL)
  expect_identical(arguments$search, "random")
  # A fit made before `search` existed searched at random.
  older <- fits$growth
  older$settings$search <- NULL
  expect_identical(latents:::.growth_refit_arguments(older, NULL)$search, "random")
})
