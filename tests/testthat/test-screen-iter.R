# `screen_iter`: the EM iterations of each start screened by the emEM search
# (Mplus STITERATIONS, Latent GOLD's start-value `iterations`). `NULL` keeps
# the default of `.latents_search_defaults()`, so every fit without it is the
# fit it was before the argument existed.

skip_on_cran()

screen_items <- names(srl)

screen_fit <- function(...) {
  quietly(lpa(srl, screen_items, 2, seed = 1, n_starts = 2, search = "emEM", ...))
}

# Iterations a start ran before it was set aside, for the starts only screened.
screened_iterations <- function(fit) {
  starts <- get_results(fit, "starts")
  subset(starts, stage == "screened")$iterations
}

# A screened start pauses at the end of the EM step or accelerated (SQUAREM)
# cycle that reaches `screen_iter`. A cycle is two or three EM steps and is not
# split, so that a resumed finalist takes exactly the steps of an unscreened
# run (test-search.R). A screened start that has not converged has therefore
# run at least `screen_iter` iterations and at most two more.
expect_screened_for <- function(fit, budget, info = NULL) {
  starts <- subset(get_results(fit, "starts"), stage == "screened")
  running <- subset(starts, !converged)$iterations
  expect_gt(length(running), 0L, label = paste("unconverged screened starts", info))
  expect_gte(min(running), budget, label = paste("fewest screened iterations", info))
  expect_lte(max(starts$iterations), budget + 2L,
             label = paste("most screened iterations", info))
}

test_that("screen_iter = NULL is the fit made without it", {
  plain <- screen_fit()
  given <- screen_fit(screen_iter = NULL)
  expect_identical(given$log_likelihood, plain$log_likelihood)
  expect_identical(get_results(given, "profiles"), get_results(plain, "profiles"))
  expect_identical(get_results(given, "starts"), get_results(plain, "starts"))
  # No field is added to a fit with the default screening.
  expect_identical(names(given), names(plain))
  expect_null(plain$screen_iter)
  expect_null(.latents_refit_controls(plain)$screen_iter)
  expect_identical(.latents_refit_controls_frame(
    list(model = .latents_refit_controls(plain)))$screen_iter, NA_integer_)
})

test_that("screen_iter = 20 is the default screening, recorded as supplied", {
  plain <- screen_fit()
  twenty <- screen_fit(screen_iter = 20)
  expect_identical(twenty$log_likelihood, plain$log_likelihood)
  expect_identical(get_results(twenty, "profiles"), get_results(plain, "profiles"))
  expect_identical(get_results(twenty, "starts"), get_results(plain, "starts"))
  expect_identical(twenty$screen_iter, 20L)
  expect_identical(.latents_search_defaults()$iterations, 20L)
})

test_that("a shorter screening runs, is recorded, and carries into refits", {
  plain <- screen_fit()
  short <- screen_fit(screen_iter = 2)
  expect_true(is.finite(short$log_likelihood))
  expect_identical(short$screen_iter, 2L)
  expect_screened_for(short, 2L)
  expect_gt(max(screened_iterations(plain)), 2L)
  controls <- .latents_refit_controls(short)
  expect_identical(controls$screen_iter, 2L)
  expect_identical(controls$n_screen, 10L)
  # A changed number of starts keeps the screening iterations.
  expect_identical(.latents_refit_controls(short, n_starts = 3)$screen_iter, 2L)
  expect_identical(.latents_refit_controls_frame(list(model = controls))$screen_iter, 2L)
  # The printed note names supplied screening iterations, and only those.
  expect_match(capture.output(print(short)), "emEM: 10 screened for 2 iterations",
               fixed = TRUE, all = FALSE)
  expect_false(any(grepl("screened for", capture.output(print(plain)), fixed = TRUE)))
})

test_that("screen_iter is capped at max_iter", {
  capped <- quietly(lpa(srl, screen_items, 2, seed = 1, n_starts = 2, search = "emEM",
                        screen_iter = 50, max_iter = 5))
  expect_lte(max(get_results(capped, "starts")$iterations), 5L)
  expect_match(capture.output(print(capped)), "screened for 5 iterations",
               fixed = TRUE, all = FALSE)
  expect_identical(
    .latents_search_screen("emEM", 2L, NULL, 5L, screen_iter = 50)$iterations, 5L)
})

test_that("the bootstrap refits with the screening the model was fitted with", {
  one <- quietly(lpa(srl, screen_items, 1, model = "EEE", seed = 1, search = "emEM",
                     n_starts = 2, screen_iter = 3))
  two <- quietly(lpa(srl, screen_items, 2, model = "EEE", seed = 1, search = "emEM",
                     n_starts = 2, screen_iter = 4))
  calls <- list()
  real <- multilpa
  local_mocked_bindings(multilpa = function(...) {
    calls[[length(calls) + 1L]] <<- list(...)$screen_iter
    real(...)
  })
  result <- quietly(bootstrap_lrt(one, two, iter = 2, seed = 3))
  expect_identical(calls, rep(list(3L, 4L), 2L))
  expect_identical(result$refit_controls$screen_iter, c(3L, 4L))
})

test_that("invalid screen_iter values are refused by class", {
  invisible(lapply(list(0, -1, 1.5, c(1, 2), "a", NA_real_, Inf, TRUE),
    function(value) {
      expect_error(lpa(srl, screen_items, 2, search = "emEM", n_starts = 2,
                       screen_iter = value),
                   class = "latents_bad_argument", info = deparse(value))
    }))
})

test_that("screen_iter is refused when the search is kmeans", {
  expect_error(lpa(srl, screen_items, 2, search = "kmeans", screen_iter = 5),
               class = "latents_bad_argument")
  # Resolved, not requested: VVI defaults to the kmeans search.
  expect_error(lpa(srl, screen_items, 2, screen_iter = 5),
               class = "latents_bad_argument")
  # lta() searches by kmeans unless asked.
  expect_error(lta(engagement_small, c("browse", "lectures"), "student", 2,
                   time = "sequence", n_starts = 2, screen_iter = 5),
               class = "latents_bad_argument")
})

test_that("the two-level profile model and the group-class families screen as asked", {
  engagement <- c("browse", "lectures", "forum_read")
  fits <- quietly(list(
    profiles = multilpa(engagement_small, engagement, "student", 2, 2, seed = 1,
                        n_starts = 2, search = "emEM", screen_iter = 3),
    additive = multilpa(course_engagement, engagement, "course", n_group_classes = 2,
                        family = "additive", seed = 1, n_starts = 2, search = "emEM",
                        screen_iter = 3)),
    classes = c(.multilpa_expected_warnings, "latents_weak_class"))
  invisible(lapply(names(fits), function(path) {
    fit <- fits[[path]]
    expect_identical(fit$screen_iter, 3L, info = path)
    expect_screened_for(fit, 3L, info = path)
    expect_identical(.latents_refit_controls(fit)$screen_iter, 3L, info = path)
  }))
})

test_that("lta screens as asked on both of its engines", {
  engagement <- c("browse", "lectures")
  fits <- quietly(list(
    transitions = lta(engagement_small, engagement, "student", 2, time = "sequence",
                      seed = 1, n_starts = 2, search = "emEM", screen_iter = 3),
    general = lta(engagement_small, engagement, "student", 2, time = "sequence",
                  mover_stayer = TRUE, seed = 1, n_starts = 2, search = "emEM",
                  screen_iter = 3)))
  invisible(lapply(names(fits), function(path) {
    fit <- fits[[path]]
    expect_identical(fit$screen_iter, 3L, info = path)
    expect_screened_for(fit, 3L, info = path)
    expect_identical(.latents_refit_controls(fit)$screen_iter, 3L, info = path)
  }))
  plain <- quietly(lta(engagement_small, engagement, "student", 2, time = "sequence",
                       seed = 1, n_starts = 2, search = "emEM"))
  given <- quietly(lta(engagement_small, engagement, "student", 2, time = "sequence",
                       seed = 1, n_starts = 2, search = "emEM", screen_iter = NULL))
  expect_identical(given$log_likelihood, plain$log_likelihood)
  expect_identical(names(given), names(plain))
})
