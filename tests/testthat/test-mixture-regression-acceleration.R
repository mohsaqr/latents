# SQUAREM for mixture_regression() (acceleration = "squarem", the default from
# 1.5.7): the same maximum as plain EM in fewer iterations, never a lower log
# likelihood, and acceleration = "none" for plain EM.

skip_on_cran()

acceleration_data <- function(seed = 4, n = 120, occasions = 4L) {
  withr::with_seed(seed, {
    class <- rep(1L + (stats::runif(n) < 0.4), each = occasions)
    time <- rep(seq_len(occasions) - 1, n)
    x <- stats::rnorm(n * occasions)
    mu <- exp(ifelse(class == 1L, 0.3 + 0.2 * time, 1.4 - 0.1 * time))
    data.frame(id = rep(seq_len(n), each = occasions), time = time, x = x,
               g = stats::rnorm(n * occasions, ifelse(class == 1L, 1 + x, 4 - x)),
               count = stats::rpois(n * occasions, mu),
               dispersed = stats::rnbinom(n * occasions, size = 1,
                                          mu = exp(ifelse(class == 1L, 0.5, 2.5))),
               zeros = stats::rpois(n * occasions, mu) *
                 stats::rbinom(n * occasions, 1L, 0.7),
               level = factor(cut(stats::rnorm(n * occasions, 2 * class + 0.3 * time),
                                  c(-Inf, 2.5, 3.5, Inf), labels = c("low", "mid", "high")),
                              ordered = TRUE))
  })
}

acceleration_cases <- list(
  gaussian = list(formula = g ~ x),
  poisson = list(formula = count ~ time, family = "poisson", id = "id", class_level = "group"),
  negative_binomial = list(formula = dispersed ~ 1, family = "negative_binomial"),
  zero_inflated = list(formula = zeros ~ time, family = "zero_inflated_poisson", id = "id",
                       class_level = "group", inflation_covariates = ~ time),
  ordinal = list(formula = level ~ time, family = "ordinal", id = "id", class_level = "group"),
  two_level = list(formula = g ~ x, id = "id", n_group_classes = 2))

# The guarantee is a likelihood no lower than plain EM's: where plain EM stops
# short (a start still climbing at max_iter, or along a direction in which the
# likelihood rises without bound, such as a class collapsing onto a few
# rows) the accelerated fit can end higher, at a different point.
test_that("SQUAREM ends no lower than plain EM, in no more iterations", {
  data <- acceleration_data()
  invisible(lapply(names(acceleration_cases), function(name) {
    fit <- function(acceleration) {
      do.call(mixture_regression, c(acceleration_cases[[name]],
                                    list(data = data, n_classes = 2, n_starts = 4, seed = 3,
                                         tol = 1e-10, max_iter = 5000,
                                         acceleration = acceleration, vcov_type = "none")))
    }
    plain <- fit("none")
    fast <- fit("squarem")
    expect_identical(fast$settings$acceleration, "squarem", info = name)
    expect_identical(plain$settings$acceleration, "none", info = name)
    # On these well-separated data both reach one maximum, within the
    # replication tolerance (1e-6 per observation).
    expect_lt(abs(as.numeric(logLik(fast)) - as.numeric(logLik(plain))),
              1e-6 * nrow(data))
    expect_gte(as.numeric(logLik(fast)) - as.numeric(logLik(plain)), -1e-6 * nrow(data))
    expect_lte(sum(fast$starts$iterations), sum(plain$starts$iterations))
  }))
})

test_that("a growth mixture seeds with plain EM whatever acceleration says", {
  fit <- mixture_regression(score ~ wave, data = subset(growth_scores, student <= 60),
                            n_classes = 2, id = "student", class_level = "group",
                            random = ~ 1, n_starts = 2, seed = 1, vcov_type = "none")
  expect_identical(fit$spec$acceleration, "none")
})

test_that("an unknown acceleration is refused", {
  data <- acceleration_data(n = 30)
  expect_error(mixture_regression(g ~ x, data, n_classes = 2, acceleration = "fast"))
})
