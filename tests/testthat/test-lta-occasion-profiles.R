# lta() with its own number of profiles at each occasion (R/lta-occasion-profiles.R).

chain_data <- function(n = 300, seed = 5) withr::with_seed(seed, {
  first <- stats::rbinom(n, 1, 0.45)
  second <- vapply(first, \(s) sample.int(3, 1, prob = if (s == 0) c(.7, .2, .1) else c(.1, .4, .5)),
                   integer(1))
  centre <- list(cbind(4 * first, 3 * first), cbind(c(0, 3.5, 7)[second], c(0, 0, 5)[second]))
  do.call(rbind, lapply(1:2, \(t) data.frame(
    id = seq_len(n), wave = t, y1 = centre[[t]][, 1] + stats::rnorm(n),
    y2 = centre[[t]][, 2] + stats::rnorm(n),
    u = ifelse(stats::runif(n) < stats::plogis(0.5 * centre[[t]][, 1] - 1.5), "yes", "no"))))
})
frame <- chain_data()
fit <- lta(frame, c("y1", "y2", "u"), id = "id", time = "wave", n_profiles = c(2, 3),
           categorical = "u", n_starts = 4, seed = 1)

test_that("the likelihood is the sum over every path of profiles", {
  p <- fit$parameters
  wide <- split(frame, frame$wave)
  density <- lapply(1:2, \(t) vapply(seq_len(c(2, 3)[t]), \(k) {
    stats::dnorm(wide[[t]]$y1, p$means[[t]][k, 1], sqrt(p$variances[[t]][k, 1])) *
      stats::dnorm(wide[[t]]$y2, p$means[[t]][k, 2], sqrt(p$variances[[t]][k, 2])) *
      p$responses[[t]][[1]][k, match(wide[[t]]$u, c("no", "yes"))]
  }, numeric(300)))
  paths <- expand.grid(a = 1:2, b = 1:3)
  likelihood <- Reduce(`+`, Map(\(a, b) p$initial[a] * density[[1]][, a] *
                                  p$transitions[[1]][a, b] * density[[2]][, b], paths$a, paths$b))
  expect_equal(as.numeric(logLik(fit)), sum(log(likelihood)), tolerance = 1e-10)
  # 2 x 2 + 2 x 3 means and as many variances, 5 response probabilities,
  # 1 initial and 2 x 2 transition parameters.
  expect_identical(attr(logLik(fit), "df"), 30L)
})

test_that("the scores are the derivative of the log likelihood", {
  spec <- fit$spec
  chart <- .lop_chart(unname(coef(fit)), fit$layout, 1e-8)
  point <- chart$to(unname(coef(fit)))
  point[chart$free] <- point[chart$free] + 0.1
  units <- split(frame, frame$wave)
  design <- list(x = lapply(units, \(d) as.matrix(d[c("y1", "y2")])),
                 codes = lapply(units, \(d) matrix(match(d$u, c("no", "yes")))),
                 last = rep(2L, 300))
  at <- \(value) .lop_unpack(chart$from(value), spec, fit$layout)
  log_likelihood <- \(value) .lop_expectation(at(value), design)$log_likelihood
  scores <- colSums(.lop_unit_scores(at(point), .lop_expectation(at(point), design), design, spec))
  numeric_scores <- vapply(chart$free, \(j) {
    step <- replace(numeric(length(point)), j, 1e-5)
    (log_likelihood(point + step) - log_likelihood(point - step)) / 2e-5
  }, numeric(1))
  expect_equal(scores[chart$free], numeric_scores, tolerance = 1e-6)
})

test_that("the tables hold one row per transition, share and parameter", {
  moves <- get_results(fit, "transitions")
  expect_identical(nrow(moves), 6L)
  expect_equal(as.vector(tapply(moves$probability, moves$from, sum)), c(1, 1))
  shares <- get_results(fit, "prevalence")
  expect_equal(as.vector(tapply(shares$probability, shares$occasion, sum)), c(1, 1))
  expect_true(all(shares$standard_error > 0))
  rows <- get_results(fit, "assignments")
  expect_identical(nrow(rows), nrow(frame))
  expect_true(all(is.na(rows$posterior_profile_3[rows$wave == 1])))
  expect_identical(names(get_results(fit, "all")), .lop_tables(fit))
  expect_identical(as.data.frame(fit), .latents_unrounded(moves))
  expect_equal(dim(vcov(fit)), rep(length(coef(fit)), 2))
  expect_true(all(is.finite(vcov(fit, type = "robust"))))
  expect_output(print(fit), "2, 3 profiles at occasions 1 to 2")
  expect_output(print(summary(fit)), "prevalence")
  expect_s3_class(plot(fit), "ggplot")
})

test_that("the order of the rows and the units of an indicator do not matter", {
  shuffled <- withr::with_seed(2, frame[sample.int(nrow(frame)), ])
  shuffled$y1 <- 10 * shuffled$y1
  again <- lta(shuffled, c("y1", "y2", "u"), id = "id", time = "wave", n_profiles = c(2, 3),
               categorical = "u", n_starts = 4, seed = 1)
  expect_equal(as.numeric(logLik(again)), as.numeric(logLik(fit)) - 600 * log(10),
               tolerance = 1e-8)
  expect_equal(get_results(again, "transitions")$probability,
               get_results(fit, "transitions")$probability, tolerance = 1e-5)
})

test_that("a missing wave and missing values stay in the likelihood", {
  holes <- subset(frame, !(id <= 30 & wave == 1) & !(id > 270 & wave == 2))
  holes$y2[holes$id %in% 31:50] <- NA
  expect_error(lta(holes, c("y1", "y2"), id = "id", time = "wave", n_profiles = c(2, 3)),
               class = "latents_bad_data")
  open <- lta(holes, c("y1", "y2"), id = "id", time = "wave", n_profiles = c(2, 3),
              missing = "fiml", n_starts = 4, seed = 1)
  expect_true(open$converged)
  expect_identical(nobs(open), 300L)
})

test_that("simulate() returns data of the fitted model", {
  drawn <- simulate(fit, n = 4000, seed = 1)
  again <- lta(drawn, c("y1", "y2", "u"), id = "id", time = "wave", n_profiles = c(2, 3),
               categorical = "u", n_starts = 2, seed = 1)
  expect_equal(get_results(again, "transitions")$probability,
               get_results(fit, "transitions")$probability, tolerance = 0.1)
})

test_that("compare_models() compares numbers of profiles by occasion", {
  smaller <- lta(frame, c("y1", "y2", "u"), id = "id", time = "wave", n_profiles = c(2, 2),
                 categorical = "u", n_starts = 4, seed = 1)
  table <- compare_models(two = smaller, three = fit)
  expect_identical(table$n_profiles, c("2, 2", "2, 3"))
  expect_equal(sum(table$bic_weight), 1)
  expect_identical(table$model[which.min(table$bic)], "three")
  expect_output(print(table), "2, 3")
  elsewhere <- lta(subset(frame, id > 10), c("y1", "y2", "u"), id = "id", time = "wave",
                   n_profiles = c(2, 2), categorical = "u", n_starts = 4, seed = 1)
  expect_error(compare_models(fit, elsewhere), class = "latents_incomparable_models")
})

test_that("a profile nobody moves to leaves the other standard errors", {
  closed <- subset(chain_data(seed = 9), TRUE)
  closed$y1[closed$wave == 2 & closed$id %in% closed$id[closed$wave == 1 & closed$y1 < 2]] <- -6
  closed$y1 <- closed$y1 + withr::with_seed(1, stats::rnorm(nrow(closed), sd = 0.3))
  expect_warning(edge <- lta(closed, "y1", id = "id", time = "wave", n_profiles = c(2, 2),
                             n_starts = 4, seed = 1), class = "latents_boundary")
  moves <- get_results(edge, "transitions")
  expect_true(any(moves$probability < 1e-6))
  expect_true(all(is.finite(get_results(edge, "profiles")$standard_error)))
})

test_that("wrong requests are refused", {
  call_with <- \(...) lta(frame, c("y1", "y2"), id = "id", time = "wave", ...)
  expect_error(call_with(n_profiles = c(2, 3, 2)), class = "latents_bad_argument")
  expect_error(call_with(n_profiles = c(2, 2.5)), class = "latents_bad_argument")
  expect_error(call_with(n_profiles = c(2, 3), order = 2), class = "latents_bad_argument")
  expect_error(call_with(n_profiles = c(2, 3), measurement = "invariant"),
               class = "latents_bad_argument")
  expect_error(get_results(fit, "nothing"), class = "latents_bad_argument")
})
