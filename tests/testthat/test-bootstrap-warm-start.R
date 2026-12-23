# Bootstrap refits start from the fit's estimates, as Latent GOLD and mclust
# start a bootstrap replicate: a refit from fresh starts can end at another
# maximum, which widens the spread of the replicates.

# Three overlapping profiles with unequal variances: the likelihood of a
# resample has other maxima, which a refit from fresh starts reaches.
warm_case <- function() {
  set.seed(2)
  n <- 200L
  class <- sample(3L, n, replace = TRUE, prob = c(.45, .35, .2))
  centres <- rbind(c(0, 0), c(2.4, 0), c(1.2, 2.2))
  sds <- c(1, 0.6, 1.4)
  data <- data.frame(y1 = centres[class, 1L] + sds[class] * stats::rnorm(n),
                     y2 = centres[class, 2L] + sds[class] * stats::rnorm(n))
  list(data = data,
       fit = suppressWarnings(lpa(data, c("y1", "y2"), n_profiles = 3,
                                  variance_model = "varying", n_starts = 30, seed = 1)))
}

# The refit as it was before: each resample from its own starts.
cold_refit <- function(fit, refit) list(fit = refit(), warm = FALSE)

test_that("a bootstrap replicate starts from the fit's estimates", {
  case <- warm_case()
  boot <- suppressWarnings(parameter_inference(case$fit, method = "bootstrap", iter = 12,
                                               seed = 3))
  expect_identical(unique(attr(boot, "replicate_start")), "estimates")
  expect_length(attr(boot, "replicate_start"), attr(boot, "n_valid"))
  agreement <- attr(boot, "replicate_agreement")
  expect_length(agreement, attr(boot, "n_valid"))
  expect_true(all(is.finite(agreement) & agreement <= 1))
  expect_identical(attr(boot, "replicates_far"),
                   attr(boot, "replicate_number")[agreement < 0.7])
})

test_that("replicates from the estimates have the spread of the Wald errors", {
  skip_on_cran()
  case <- warm_case()
  wald <- suppressWarnings(parameter_inference(case$fit))
  run <- function() {
    suppressWarnings(parameter_inference(case$fit, method = "bootstrap", iter = 60,
                                         seed = 9))
  }
  warm <- run()
  cold <- local({
    testthat::local_mocked_bindings(.latents_bootstrap_refit = cold_refit,
                                    .package = "latents")
    run()
  })
  expect_identical(nrow(warm), nrow(wald))
  expect_identical(unique(attr(warm, "replicate_start")), "estimates")
  expect_identical(unique(attr(cold, "replicate_start")), "starts")
  compared <- is.finite(wald$standard_error) & wald$standard_error > 0
  ratio_warm <- (warm$standard_error / wald$standard_error)[compared]
  ratio_cold <- (cold$standard_error / wald$standard_error)[compared]
  # Mini-ci run 20261223-105054-latents-p5-boot: from the estimates a median
  # of 1.12 and a largest ratio of 1.19; from ten fresh starts 1.76 and 9.76,
  # with replicates whose posteriors overlap the fit's by 0.21.
  expect_gt(stats::median(ratio_warm), 0.8)
  expect_lt(stats::median(ratio_warm), 1.4)
  expect_lt(max(ratio_warm), 1.6)
  expect_gt(max(ratio_cold), 2 * max(ratio_warm))
  expect_gt(stats::median(ratio_cold), stats::median(ratio_warm))
  expect_gt(min(attr(warm, "replicate_agreement")), 0.7)
  expect_length(attr(warm, "replicates_far"), 0L)
  expect_lt(min(attr(cold, "replicate_agreement")), 0.5)
  expect_gt(length(attr(cold, "replicates_far")), 0L)
})

test_that("a start from the estimates that fails gives way to the model's starts", {
  calls <- 0L
  refit <- function() {
    calls <<- calls + 1L
    if (calls == 1L) {
      latents:::.latents_replicate_taken()
      stop("the start from the estimates failed")
    }
    list(converged = TRUE)
  }
  started <- latents:::.latents_bootstrap_refit(list(), refit)
  expect_identical(calls, 2L)
  expect_false(started$warm)
  expect_true(started$fit$converged)
  # A refit that fails from its own starts is the replicate's failure.
  expect_error(latents:::.latents_bootstrap_refit(list(), function() stop("no fit")),
               "no fit")
  # Nothing is offered once the refit has returned.
  expect_null(latents:::.latents_replicate_warm("multilpa"))
})

test_that("replicates far from the fit are listed and warned about", {
  table <- structure(
    data.frame(parameter = c("a", "b"), estimate = c(1, 2)),
    replicates = matrix(c(1, 1.1, 0.9, 2, 2.2, 1.8), 3L, 2L))
  drawn <- list(start = c("estimates", NA, "starts", "estimates"),
                agreement = c(0.97, NA, 0.52, NA))
  valid <- c(TRUE, FALSE, TRUE, TRUE)
  expect_warning(
    marked <- latents:::.latents_bootstrap_table(table, valid, drawn),
    class = "latents_bootstrap_far")
  expect_identical(attr(marked, "replicates_far"), 3L)
  expect_identical(attr(marked, "replicate_start"), c("estimates", "starts", "estimates"))
  expect_identical(attr(marked, "replicate_agreement"), c(0.97, 0.52, NA))
  drawn$agreement[3L] <- 0.9
  expect_no_warning(latents:::.latents_bootstrap_table(table, valid, drawn))
})

test_that("the null model of a bootstrap likelihood-ratio test starts from its values", {
  case <- warm_case()
  null <- suppressWarnings(lpa(case$data, c("y1", "y2"), n_profiles = 2,
                               variance_model = "varying", n_starts = 10, seed = 1))
  offered <- integer()
  testthat::local_mocked_bindings(
    .latents_bootstrap_refit = function(fit, refit) {
      offered <<- c(offered, if (is.null(fit)) NA_integer_ else as.integer(fit$n_profiles))
      list(fit = refit(), warm = FALSE)
    }, .package = "latents")
  test <- suppressWarnings(bootstrap_lrt(null, case$fit, iter = 2, n_starts = 2, seed = 5))
  expect_s3_class(test, "multilpa_bootstrap_lrt")
  # The null is offered its own fit, the alternative none.
  expect_identical(offered, c(2L, NA, 2L, NA))
})
