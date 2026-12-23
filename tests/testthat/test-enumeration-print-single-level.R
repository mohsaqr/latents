## The summary print of a single-level grid speaks of the grid it has: no
## "group class", one row per criterion when the two sample-size conventions
## coincide, a reason instead of a table of empty knees, and counted nouns.

fmm_vars <- c("cognitive_strategies", "intrinsic_value", "self_efficacy",
              "self_regulation", "test_anxiety")

test_that("a single-level fmm grid prints without group classes or duplicate conventions", {
  grid <- enumerate_fmm(srl, fmm_vars, n_profiles = 1:2, model = c("CCU", "FMM-2"),
                        n_starts = 2, seed = 1)
  printed <- capture.output(print(summary(grid)))
  expect_false(any(grepl("group class", printed, fixed = TRUE)))
  expect_false(any(grepl("convention", printed, fixed = TRUE)))
  expect_false(any(grepl("candidate(s)", printed, fixed = TRUE)))
  expect_false(any(grepl("1 candidates", printed, fixed = TRUE)))
  # Two numbers of profiles: no line has three points, so no knee table.
  expect_true(any(grepl("No knee: fewer than three candidates", printed, fixed = TRUE)))
  expect_false(any(grepl("knee_candidate", printed, fixed = TRUE)))
  # Each criterion once.
  best <- get_best(grid)
  pattern <- sprintf("^ *(%s) ", paste(unique(best$criterion), collapse = "|"))
  table_lines <- printed[grepl(pattern, printed)]
  expect_identical(length(table_lines), length(unique(best$criterion)))
})

test_that("the knee lines of a single-level grid are named by structure alone", {
  grid <- enumerate_lpa(srl, fmm_vars[1:3], n_profiles = 1:3, model = c("EEI", "VVI"),
                        n_starts = 2, seed = 1)
  knees <- get_knees(grid)
  expect_false(any(grepl("group class", knees$line, fixed = TRUE)))
  expect_setequal(knees$line[knees$direction == "profiles"], c("EEI", "VVI"))
  one <- enumerate_lpa(srl, fmm_vars[1:3], n_profiles = 1:3, model = "EEI",
                       n_starts = 2, seed = 1)
  expect_identical(unique(get_knees(one)$line), "all candidates")
})

test_that(".latents_line_name() names only what the grid varies", {
  expect_identical(.latents_line_name(1L, "EEI", FALSE, FALSE), "all candidates")
  expect_identical(.latents_line_name(1L, "EEI", FALSE, TRUE), "EEI")
  expect_identical(.latents_line_name(c(1L, 2L), c("EEI", "EEI"), TRUE, FALSE),
                   c("1 group class", "2 group classes"))
  expect_identical(.latents_line_name(2L, "VVI", TRUE, TRUE), "2 group classes, VVI")
  expect_identical(.latents_line_name(1L, NA_character_, FALSE, TRUE), "all candidates")
})

test_that(".latents_conventions_differ() is TRUE only when a criterion's minima differ", {
  same <- data.frame(criterion = c("aic", "bic", "bic"),
                     convention = c(NA, "groups", "individuals"),
                     candidate = c("a", "b", "b"), value = c(1, 2, 2))
  expect_false(.latents_conventions_differ(same))
  other <- same
  other$candidate[3] <- "c"
  expect_true(.latents_conventions_differ(other))
  shifted <- same
  shifted$value[3] <- 3
  expect_true(.latents_conventions_differ(shifted))
  expect_false(.latents_conventions_differ(data.frame(criterion = "aic", candidate = "a",
                                                      value = 1)))
})
