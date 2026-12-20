# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Six cases of the Mplus fixture kit (equivalence/mplus-fixtures) whose inputs
# need full Mplus, run with Mplus 9.1.1 on 2026-12-20 and carried here by
# fixtures/make-mplus-fixture-kit.R:
#
#   knownclass-lca    lca(known_class = ), `invariance = "measurement"` and
#                     `"none"` (KNOWNCLASS, c ON g), g(3) c(3), 8 items
#   enumeration       enumerate_lpa(), 1-5 profiles on 10 indicators:
#                     criteria, entropy, LMR (TECH11), bootstrap_lrt() (TECH14)
#   fmm-clark         fmm(): Clark et al. FMM-2, FMM-3, FMM-4, MLR; 2 factors,
#                     8 indicators, 3 classes
#   fmm-clark-small   its twin: 1 factor, 6 indicators, 2 classes
#   fmm-mfa           fmm(loadings = , variance_model = ): mixtures of factor
#                     analysers CCU, UCU, UUU, ML; 2 factors, 10 indicators,
#                     3 classes
#   fmm-mfa-small     its twin
#
# Each case file (fixtures/mplus-fixture-kit/cases) fits latents to the data
# file Mplus read (fixtures/mplus-fixture-kit/data, written from the case's
# seeded draw; a draw on another platform differs in the last digits, so the
# file is read and the draw only checked against it) and maps its estimates
# to the rows Mplus prints (classes paired by a parameter, never by number);
# the Mplus side is read from Mplus's own outputs
# (fixtures/mplus-fixture-kit/outputs). A row's
# tolerance is half a unit of Mplus's last printed place unless the case
# gives a basis for a wider one; rows are declared in groups of one tolerance.

skip_without_reference("MplusAutomation")
kit_fixture <- reference_fixture("fixtures/mplus-fixture-kit.json")
kit_root <- file.path("fixtures", "mplus-fixture-kit")
kit_env <- new.env(parent = globalenv())
sys.source(file.path(kit_root, "helpers.R"), envir = kit_env)
# The case files, each read in an environment that sees the helpers (the
# kit's own loader reads them with the helpers in the global environment).
kit_cases <- unlist(lapply(sort(list.files(file.path(kit_root, "cases"), "[.]R$",
                                           full.names = TRUE)), function(file) {
  env <- new.env(parent = kit_env)
  sys.source(file, envir = env)
  if (!is.null(env$cases)) env$cases else list(env$case)
}), recursive = FALSE)
names(kit_cases) <- vapply(kit_cases, `[[`, character(1), "id")

kit_covers <- list(
  "knownclass-lca" = c("lca()", "parameter_inference()"),
  "enumeration" = c("enumerate_lpa()", "bootstrap_lrt()"),
  "fmm-clark" = "fmm()", "fmm-clark-small" = "fmm()",
  "fmm-mfa" = "fmm()", "fmm-mfa-small" = "fmm()")

invisible(lapply(names(kit_covers), function(id) {
  test_that(sprintf("Mplus fixture %s agrees with Mplus 9.1.1", id), {
    case <- kit_cases[[id]]
    runs <- kit_fixture$runs[kit_fixture$runs$case == id, ]
    expect_gt(nrow(runs), 0L)
    drawn <- case$data()
    file <- reference_data(file.path("fixtures", "mplus-fixture-kit", "data",
                                     unique(runs$data)))
    expect_identical(unname(tools::md5sum(file)), unique(runs$data_md5))
    data <- utils::read.table(file, sep = " ", na.strings = ".", col.names = names(drawn))
    # The case file and the data file belong together.
    expect_equal(as.matrix(data), as.matrix(drawn), tolerance = 1e-8,
                 ignore_attr = TRUE)
    outputs <- stats::setNames(lapply(runs$input, function(input) {
      kit_env$read_mplus(file.path(kit_root, "outputs", sub("[.]inp$", ".out", input)))
    }), runs$model)
    outputs <- outputs[names(case$models)]
    rows <- case$compare(outputs, case$fit(data), data)
    expect_gt(nrow(rows), 0L)
    # For the kit's own record (comparison-<case>.csv): the rows, when asked.
    if (nzchar(Sys.getenv("LATENTS_KIT_ROWS"))) {
      utils::write.csv(rows, file.path(Sys.getenv("LATENTS_KIT_ROWS"),
                                       sprintf("comparison-%s.csv", id)), row.names = FALSE)
    }
    rows$quantity <- make.unique(as.character(rows$quantity))
    groups <- split(rows, sprintf("%s|%.12g", rows$basis, rows$tolerance))
    invisible(lapply(groups, function(group) {
      expect_reference(stats::setNames(group$latents, group$quantity),
                       stats::setNames(group$mplus, group$quantity),
                       reference = kit_fixture, covers = kit_covers[[id]],
                       tolerance = group$tolerance[[1L]],
                       quantity = sprintf("Mplus fixture %s: %d rows, tolerance basis %s",
                                          id, nrow(group), group$basis[[1L]]))
    }))
  })
}))
