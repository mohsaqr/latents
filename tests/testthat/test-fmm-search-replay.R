# A refit of fmm()'s default search with three or more profiles repeats it
# (Codex review of 2026-12-24, finding 12). The fit recorded 500 screened
# starts, both pools together, and 30 run to the end; given both, the refits
# of the bootstrap, bootstrap_lrt() and sensitivity() screened one pool of
# 500, ran 30 where the fit ran 50, and varied no start's factor parameters.

skip_on_cran()

replay_vars <- paste0("y", 1:4)
replay_data <- withr::with_seed(3, {
  n <- 150L
  profile <- sample(1:3, n, replace = TRUE)
  score <- stats::rnorm(n)
  values <- outer(c(-2, 0, 2)[profile] + 0.6 * score, c(1, 0.8, 0.7, 0.9)) +
    matrix(stats::rnorm(n * 4L, sd = 0.5), n, 4L)
  stats::setNames(as.data.frame(values), replay_vars)
})
# The refit as the bootstrap and sensitivity() make it: the fit's own
# arguments and recorded controls.
replay <- function(fit, seed, ...) {
  controls <- .latents_refit_controls(fit, ...)
  quietly(do.call(.latents_refit_estimator(fit), c(
    list(data = replay_data), .multilpa_refit_arguments(fit),
    list(n_starts = controls$n_starts, n_screen = controls$n_screen,
         screen_iter = controls$screen_iter, max_iter = controls$max_iter,
         tol = controls$tol, seed = seed))))
}

test_that("the refit of a default search with three profiles screens both pools again", {
  fit <- quietly(fmm(replay_data, replay_vars, 3, seed = 2, screen_iter = 2, max_iter = 30,
                     tol = 1e-4))
  ran <- function(x) sum(x$starts$stage == "final")
  expect_identical(fit$second_pool, list(after = 150L, n_starts = 20L))
  expect_identical(c(fit$n_starts, fit$n_screen, nrow(fit$starts), ran(fit)),
                   c(30L, 500L, 500L, 50L))
  expect_identical(.latents_refit_controls(fit)$n_screen, 150L)
  again <- replay(fit, seed = 2)
  expect_identical(c(nrow(again$starts), ran(again)), c(500L, 50L))
  expect_identical(again$starts, fit$starts)
  expect_identical(again$log_likelihood, fit$log_likelihood)
  expect_identical(again$second_pool, fit$second_pool)
  # Another number of starts is a search that was given: one pool.
  few <- replay(fit, seed = 2, n_starts = 4L)
  expect_identical(c(nrow(few$starts), ran(few)), c(20L, 4L))
  expect_null(few$second_pool)
})

test_that("a search that was given has one pool, and so has its refit", {
  fit <- quietly(fmm(replay_data, replay_vars, 3, seed = 2, n_starts = 4, n_screen = 12,
                     screen_iter = 2, max_iter = 30, tol = 1e-4))
  expect_null(fit$second_pool)
  again <- replay(fit, seed = 2)
  expect_identical(again$starts, fit$starts)
  expect_identical(sum(again$starts$stage == "final"), 4L)
  # The internal name of the replay is no control of fmm() by itself: without
  # the fit's own pool it adds nothing.
  alone <- quietly(fmm(replay_data, replay_vars, 3, seed = 2, n_starts = 4, n_screen = 12,
                       screen_iter = 2, max_iter = 30, tol = 1e-4,
                       .second_pool = list(n_starts = 30L, n_screen = 150L)))
  expect_identical(alone$starts, fit$starts)
})
