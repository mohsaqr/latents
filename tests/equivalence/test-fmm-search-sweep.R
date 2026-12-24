# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm(): does its default search find the maximum Mplus and Latent GOLD find?
#
# The search sweep (equivalence/fmm-search-sweep/, 2026-12-23 and 24): 42 data sets
# of continuous indicators (32 simulated: one and two factors, 4 to 12
# indicators, 200 to 2000 rows, one to four generating classes, classes well
# and poorly separated, small classes of 5 to 10%, heavy tails; and
# one_factor, two_factor, User's Guide example 7.17 and latents::srl), each
# under the mixtures of factor analysers CCU and UUU and Clark et al.'s FMM-1
# to FMM-4 with two to four classes. Mplus 9.1.1 ran every model with STARTS =
# 500 125, Latent GOLD 6.1 a third of them with 200 or 400 start sets, and
# fmm() every model with its defaults and seed = 1. The fixtures hold every
# model's numbers; this file fits again the models the sweep fitted in a
# minute or less (`test` in the fixture) and declares, model by model, how
# fmm()'s log likelihood stands to each program's:
#
#   equal                      the same maximum: within 6e-8 of Mplus's value
#                              (Mplus's SAVEDATA value has eight significant
#                              digits), within 1e-9 of Latent GOLD's
#   Mplus inadmissible         Mplus's best solution has a factor or residual
#                              variance below zero, or a factor covariance
#                              matrix that is not positive definite, which no
#                              factor mixture has; fmm() stays inside the
#                              parameter space and ends lower. Where Mplus was run again with the
#                              variances kept above zero (MODEL CONSTRAINT)
#                              and ended inside the parameter space, that
#                              run is the reference.
#   latents higher / lower     a different local maximum, declared with the
#                              number of Mplus's 125 final starts that
#                              reached its best
#
# The relation of each model was fixed from the sweep
# (fixtures/make-fmm-search-sweep.R); a fit that no longer stands as declared
# fails here.

sweep_mplus <- reference_fixture("fixtures/fmm-search-sweep-mplus.json")
sweep_latentgold <- reference_fixture("fixtures/fmm-search-sweep-latentgold.json")
sweep_cells <- sweep_mplus$cells[sweep_mplus$cells$test, ]

sweep_data <- function(dataset) {
  utils::read.csv(reference_data(sprintf("data/fmm-search-sweep-%s.csv", dataset)))
}
sweep_frames <- stats::setNames(lapply(unique(sweep_cells$dataset), sweep_data),
                                unique(sweep_cells$dataset))
# fmm() with its default search; only the seed is given.
sweep_fit <- function(cell) {
  quietly(fmm(sweep_frames[[cell$dataset]], paste0("y", seq_len(cell$d)), n_profiles = cell$K,
              n_factors = cell$q, loadings = cell$loadings, variance_model = cell$variance_model,
              intercepts = cell$intercepts, factor_variances = cell$factor_variances, seed = 1),
          c(.multilpa_expected_warnings, "latents_all_starts_boundary"))
}
sweep_fits <- stats::setNames(lapply(seq_len(nrow(sweep_cells)), \(i) sweep_fit(sweep_cells[i, ])),
                              sweep_cells$cell)
sweep_ours <- data.frame(
  cell = sweep_cells$cell,
  log_likelihood = vapply(sweep_fits, \(fit) as.numeric(logLik(fit)), numeric(1)),
  n_parameters = vapply(sweep_fits, \(fit) as.integer(attr(logLik(fit), "df")), integer(1)),
  smallest_class = vapply(sweep_fits, \(fit) min(colMeans(fit$subject_posteriors)), numeric(1)),
  row.names = NULL)
sweep_rows <- function(cells) sweep_ours[match(cells, sweep_ours$cell), ]
sweep_covers <- c("fmm()", "logLik.multilpa()")

test_that("the fits are the sweep's, and count Mplus's parameters", {
  # The refit is the fit the sweep recorded: the relations below were fixed
  # from it.
  expect_equal(sweep_ours$log_likelihood, sweep_cells$latents_after, tolerance = 1e-9)
  expect_reference(sweep_ours[c("cell", "n_parameters")],
                   data.frame(cell = sweep_cells$cell, n_parameters = sweep_cells$mplus_npar),
                   reference = sweep_mplus, covers = sweep_covers,
                   quantity = "number of free parameters, CCU, UUU and FMM-1 to FMM-4, two to four classes",
                   tolerance = 0, key = "cell")
})

test_that("where Mplus's solution is a factor mixture, fmm()'s default search ends at Mplus's maximum", {
  equal <- sweep_cells[sweep_cells$mplus_relation == "equal", ]
  stopifnot("some models are equal" = nrow(equal) > 0L)
  expect_reference(sweep_rows(equal$cell)[c("cell", "log_likelihood")],
                   data.frame(cell = equal$cell, log_likelihood = equal$mplus_ll),
                   reference = sweep_mplus, covers = sweep_covers,
                   quantity = "log likelihood at the best maximum, default search against STARTS = 500 125",
                   tolerance = sweep_mplus$tolerance, measure = "relative", key = "cell",
                   note = "Mplus's value has eight significant digits (SAVEDATA: RESULTS).")
  expect_reference(sweep_rows(equal$cell)[c("cell", "smallest_class")],
                   data.frame(cell = equal$cell, smallest_class = equal$mplus_min_share),
                   reference = sweep_mplus, covers = "fmm()",
                   quantity = "share of the smallest class at the common maximum",
                   tolerance = 5e-4, key = "cell",
                   note = "Mplus prints the class proportions to five decimals.")
})

test_that("Mplus's inadmissible solutions are declared, and its bounded run is the reference", {
  inadmissible <- sweep_cells[sweep_cells$mplus_relation == "Mplus inadmissible", ]
  skip_if(nrow(inadmissible) == 0L, "no fitted model has an inadmissible Mplus solution")
  invisible(lapply(split(inadmissible, inadmissible$mplus_inadmissible), \(cells) {
    expect_known_difference(
      sweep_rows(cells$cell)[c("cell", "log_likelihood")],
      data.frame(cell = cells$cell, log_likelihood = cells$mplus_ll),
      reference = sweep_mplus, covers = sweep_covers,
      quantity = sprintf("log likelihood where Mplus's best solution has %s",
                         cells$mplus_inadmissible[1L]),
      tolerance = sweep_mplus$tolerance, measure = "relative", key = "cell",
      reason = sprintf(paste(
        "Mplus's best solution has %s (MODEL RESULTS), which is no factor mixture model: its log",
        "likelihood is above every admissible one. fmm() keeps every variance above `min_variance`",
        "and every factor covariance matrix positive definite, and reports the best maximum inside",
        "the parameter space, which is lower."), cells$mplus_inadmissible[1L]),
      agrees_with = "Mplus with MODEL CONSTRAINT keeping every variance above zero, where that run ends inside")
  }))
  bounded <- sweep_cells[sweep_cells$bounded_relation %in% "equal", ]
  skip_if(nrow(bounded) == 0L, "no bounded Mplus run of a fitted model ended inside")
  expect_reference(sweep_rows(bounded$cell)[c("cell", "log_likelihood")],
                   data.frame(cell = bounded$cell, log_likelihood = bounded$bounded_ll),
                   reference = sweep_mplus, covers = sweep_covers,
                   quantity = "log likelihood against Mplus with every variance kept above zero",
                   tolerance = sweep_mplus$tolerance, measure = "relative", key = "cell")
  # Where the bounded run and fmm() end at different solutions, model by model.
  apart <- sweep_cells[sweep_cells$bounded_relation %in%
                         c("latents higher", "latents lower", "Mplus variance at zero"), ]
  invisible(lapply(seq_len(nrow(apart)), \(i) {
    cell <- apart[i, ]
    expect_known_difference(
      sweep_rows(cell$cell)[c("cell", "log_likelihood")],
      data.frame(cell = cell$cell, log_likelihood = cell$bounded_ll),
      reference = sweep_mplus, covers = sweep_covers,
      quantity = sprintf("log likelihood, %s, against Mplus with every variance kept above zero",
                         cell$cell),
      tolerance = sweep_mplus$tolerance, measure = "relative", key = "cell",
      reason = sprintf(paste(
        "fmm() ends %s the bounded Mplus run (%.4f against %.4f), whose smallest variance is %.4f",
        "and smallest class %.1f%%; fmm()'s smallest class is %.1f%%. %s"),
        if (cell$latents_after > cell$bounded_ll) "above" else "below",
        cell$latents_after, cell$bounded_ll, cell$bounded_min_variance,
        100 * cell$bounded_min_share, 100 * cell$latents_after_smallest_class,
        if (cell$bounded_relation == "Mplus variance at zero") paste(
          "Mplus's run ends with a variance at zero in a model whose variances differ across",
          "classes, where the likelihood has no maximum; fmm() reports a converged maximum.") else
          "A different local maximum; fmm()'s default search did not reach the other."))
  }))
})

test_that("the other maxima are declared, model by model", {
  other <- sweep_cells[sweep_cells$mplus_relation %in% c("latents higher", "latents lower"), ]
  skip_if(nrow(other) == 0L, "every fitted model is equal or has an inadmissible Mplus solution")
  invisible(lapply(seq_len(nrow(other)), \(i) {
    cell <- other[i, ]
    expect_known_difference(
      sweep_rows(cell$cell)[c("cell", "log_likelihood")],
      data.frame(cell = cell$cell, log_likelihood = cell$mplus_ll),
      reference = sweep_mplus, covers = sweep_covers,
      quantity = sprintf("log likelihood, %s (a different local maximum)", cell$cell),
      tolerance = sweep_mplus$tolerance, measure = "relative", key = "cell",
      reason = sprintf(paste(
        "A different local maximum: fmm() ends %s Mplus (%.4f against %.4f). Mplus's best was reached",
        "by %d of its 125 final starts and has a smallest class of %.1f%%; fmm()'s has %.1f%%."),
        if (cell$mplus_relation == "latents higher") "above" else "below",
        cell$latents_after, cell$mplus_ll, cell$mplus_replicated, 100 * cell$mplus_min_share,
        100 * cell$latents_after_smallest_class))
  }))
})

test_that("fmm()'s default search ends at Latent GOLD's maximum", {
  cells <- sweep_latentgold$cells[sweep_latentgold$cells$test, ]
  equal <- cells[cells$latentgold_relation == "equal", ]
  stopifnot("some models are equal" = nrow(equal) > 0L)
  expect_reference(sweep_rows(equal$cell)[c("cell", "log_likelihood")],
                   data.frame(cell = equal$cell, log_likelihood = equal$lg_ll),
                   reference = sweep_latentgold, covers = sweep_covers,
                   quantity = "log likelihood at the best maximum, default search against 200 or 400 start sets",
                   tolerance = sweep_latentgold$tolerance, measure = "relative", key = "cell")
  other <- cells[cells$latentgold_relation != "equal", ]
  skip_if(nrow(other) == 0L, "every fitted model is equal to Latent GOLD's")
  invisible(lapply(seq_len(nrow(other)), \(i) {
    cell <- other[i, ]
    expect_known_difference(
      sweep_rows(cell$cell)[c("cell", "log_likelihood")],
      data.frame(cell = cell$cell, log_likelihood = cell$lg_ll),
      reference = sweep_latentgold, covers = sweep_covers,
      quantity = sprintf("log likelihood, %s (not Latent GOLD's solution)", cell$cell),
      tolerance = sweep_latentgold$tolerance, measure = "relative", key = "cell",
      reason = if (cell$latentgold_relation == "Latent GOLD variance at its bound") sprintf(paste(
        "Latent GOLD's solution has %d variance(s) on the bound (Activated Constraints), where the",
        "likelihood of a class-specific variance is unbounded or the solution is not a maximum;",
        "fmm() sets such starts aside (boundary = \"exclude\") and reports the best interior maximum."),
        cell$lg_constraints) else sprintf(
        "A different local maximum: fmm() ends %s Latent GOLD (%.4f against %.4f).",
        if (cell$latentgold_relation == "latents higher") "above" else "below",
        cell$latents_after, cell$lg_ll))
  }))
})

test_that("enumerate_fmm() reports the maxima fmm() reports, which are Mplus's", {
  # One data set, the six models with two classes: each candidate is fitted
  # with fmm()'s search, so it is the fit above.
  dataset <- names(which.max(table(sweep_cells$dataset[sweep_cells$K == 2L & sweep_cells$q == 1L])))
  cells <- sweep_cells[sweep_cells$dataset == dataset & sweep_cells$K == 2L, ]
  names_of <- c(ccu = "CCU", uuu = "UUU", fmm1 = "FMM-1", fmm2 = "FMM-2", fmm3 = "FMM-3",
                fmm4 = "FMM-4")
  grid <- quietly(enumerate_fmm(sweep_frames[[dataset]], paste0("y", seq_len(cells$d[1L])),
                                n_profiles = 2, model = unname(names_of[cells$model]), seed = 1))
  candidates <- get_candidates(grid)
  code <- sub("-", "", names_of[cells$model])
  found <- candidates$log_likelihood[match(code, sub("-[0-9]+$", "", candidates$model))]
  expect_equal(found, sweep_rows(cells$cell)$log_likelihood, tolerance = 1e-10)
  equal <- cells$mplus_relation == "equal"
  expect_reference(data.frame(cell = cells$cell[equal], log_likelihood = found[equal]),
                   data.frame(cell = cells$cell[equal], log_likelihood = cells$mplus_ll[equal]),
                   reference = sweep_mplus, covers = "enumerate_fmm()",
                   quantity = "log likelihood of each candidate, two classes",
                   tolerance = sweep_mplus$tolerance, measure = "relative", key = "cell")
})
