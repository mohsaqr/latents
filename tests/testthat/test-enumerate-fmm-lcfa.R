## Latent class factor analysis (FMM-1) gives its factors no variance, so q
## factors need q + 1 profiles. fmm() refuses fewer; a grid records the
## refusal for each such candidate instead of fitting a model whose loadings
## the likelihood does not depend on.

lcfa_vars <- c("cognitive_strategies", "intrinsic_value", "self_efficacy",
               "self_regulation", "test_anxiety")

test_that("fmm() refuses latent class factor analysis with too few profiles", {
  expect_error(fmm(srl, lcfa_vars, n_profiles = 1, factor_variances = "zero",
                   intercepts = "equal"),
               class = "latents_unidentified")
})

test_that("a grid records the FMM-1 candidates with too few profiles as failed", {
  grid <- enumerate_fmm(srl, lcfa_vars, n_profiles = 1:2, model = c("CCU", "FMM-1"),
                        n_starts = 2, seed = 1)
  table <- get_candidates(grid)
  failed <- table$candidate == "profiles1_FMM1-1"
  expect_true(is.na(table$log_likelihood[failed]))
  expect_match(table$error[failed], "at least 2 profiles", fixed = TRUE)
  expect_false(anyNA(table$log_likelihood[!failed]))
  expect_error(get_candidate(grid, "profiles1_FMM1-1"), class = "latents_failed_candidate")
  # The two-profile candidate is the fit fmm() gives for the same model.
  single <- fmm(srl, lcfa_vars, n_profiles = 2, factor_variances = "zero",
                intercepts = "equal", n_starts = 2, seed = 1)
  expect_equal(table$log_likelihood[table$candidate == "profiles2_FMM1-1"],
               single$log_likelihood, tolerance = 1e-6)
})

test_that(".latents_require_lcfa_profiles() passes other structures and enough profiles", {
  expect_null(.latents_require_lcfa_profiles("VVI", 1L))
  expect_null(.latents_require_lcfa_profiles("CCU-1", 1L))
  expect_null(.latents_require_lcfa_profiles("FMM1-2", 3L))
  expect_error(.latents_require_lcfa_profiles("FMM1-2", 2L), class = "latents_unidentified")
  expect_null(.latents_require_lcfa_profiles(NULL, 1L))
})

test_that("an FMM-1 candidate with too few profiles does not stop a grid of one profile", {
  # Codex review of 2026-12-24, finding 15: the structures were checked with
  # the largest number of profiles before any candidate was fitted.
  grid <- enumerate_fmm(srl, lcfa_vars, n_profiles = 1, model = c("CCU", "FMM-1"),
                        n_starts = 2, seed = 1)
  table <- get_candidates(grid)
  failed <- table$candidate == "profiles1_FMM1-1"
  expect_identical(sum(failed), 1L)
  expect_true(is.na(table$log_likelihood[failed]))
  expect_match(table$error[failed], "at least 2 profiles", fixed = TRUE)
  expect_true(is.finite(table$log_likelihood[!failed]))
  # Two factors need three profiles: the candidates with fewer keep their rows.
  two <- get_candidates(quietly(enumerate_fmm(srl, lcfa_vars, n_profiles = 2, n_factors = 2,
                                              model = c("CCU", "FMM-1"), n_starts = 2, seed = 1)))
  expect_match(two$error[two$candidate == "profiles2_FMM1-2"], "at least 3 profiles",
               fixed = TRUE)
  expect_true(is.finite(two$log_likelihood[two$candidate == "profiles2_CCU-2"]))
})
