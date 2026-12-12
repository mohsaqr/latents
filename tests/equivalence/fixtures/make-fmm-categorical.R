# Writes the stored references of test-fmm-categorical.R from the kit in
# equivalence/fmm-categorical/ (2026-12-12; see its README.md) and copies the
# kit's data to tests/equivalence/data/:
#
#   fixtures/fmm-categorical-{mplus,latentgold,randomlca}.json
#     mplus       Mplus 9.1.1 (full licence), ALGORITHM = INTEGRATION with
#                 INTEGRATION = 100 (rectangular, adaptive), MLR: log
#                 likelihood, parameter count, and the SAVEDATA: RESULTS
#                 estimates and MLR standard errors mapped to fmm()'s
#                 parameters (eight digits). Cases: ex7.27 mixture IRT,
#                 mixed Rasch, equal thresholds; dentistry random-effect
#                 LCA; mixed cumulative/binary/count indicators.
#     mplus_ug    The posted Mplus User's Guide ex7.27 outputs: Mplus 8
#                 (STARTS = 50 5) -8193.989 and Mplus 9.1.1 (STARTS = 400
#                 100) -8192.800, both with the default 15-point rule.
#     latentgold  Latent GOLD 6.1, 100 quadrature nodes, write= files: log
#                 likelihoods of the five Latent GOLD cases.
#     randomlca   randomLCA 1.1.5 randomLCA(random = TRUE, constload = FALSE,
#                 quadpoints = 61, penalty = 0) on the dentistry patterns.
#     jstats      JStats (branch latents-sync, commit f45cb6099),
#                 tests/stats/latent/latent-kernel-factor-numerical-equivalence.test.ts
#                 lines 63-66: the converged-integral maximum of ex7.27,
#                 -8193.987979 (read only; not run).
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-fmm-categorical.R
kit <- file.path("equivalence", "fmm-categorical")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/fmm-categorical is present" =
            file.exists(file.path(kit, "references.rds")))
references <- readRDS(file.path(kit, "references.rds"))
data_files <- paste0("fmm-categorical-", c("ex727.dat", "dentistry.dat", "mixed.dat"))
data_paths <- file.path("tests", "equivalence", "data", data_files)
invisible(file.copy(file.path(kit, "data", c("ex727.dat", "dentistry.dat", "mixed.dat")),
                    data_paths, overwrite = TRUE))
data_entry <- function(paths) {
  lapply(paths, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}
provenance <- function(program, version, paths, source) {
  list(program = program, version = version,
       generated_by = "tests/equivalence/fixtures/make-fmm-categorical.R",
       generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
       data = data_entry(paths), source = source)
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", name),
                       digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null")
}
cases <- list(ex727_irt = references$ex727_irt, ex727_rasch = references$ex727_rasch,
              ex727_equal = references$ex727_equal, dentistry = references$dentistry,
              mixed = references$mixed)
write_fixture(list(
  provenance = provenance("Mplus", "9.1.1 (Mac)", data_paths,
                          "equivalence/fmm-categorical/mplus/<case>/<case>.est and .out"),
  cases = lapply(cases, function(case) {
    list(log_likelihood = case$mplus_log_likelihood,
         n_parameters = length(case$mplus_theta),
         estimates = as.list(case$mplus_theta),
         standard_errors = if (!is.null(case$mplus_se)) {
           as.list(stats::setNames(case$mplus_se, names(case$mplus_theta)))
         })
  }),
  posted = list(mplus8 = -8193.989, mplus911 = -8192.800)),
  "fmm-categorical-mplus.json")
write_fixture(list(
  provenance = provenance("Latent GOLD", "6.1", data_paths,
                          "equivalence/fmm-categorical/latentgold/returned/<case>_write.txt"),
  log_likelihood = list(ex727_irt = references$ex727_irt$latentgold_log_likelihood,
                        ex727_rasch = references$ex727_rasch$latentgold_log_likelihood,
                        ex727_equal = references$ex727_equal$latentgold_log_likelihood,
                        dentistry = references$dentistry$latentgold_log_likelihood,
                        mixed_adjacent = references$mixed$latentgold_log_likelihood)),
  "fmm-categorical-latentgold.json")
write_fixture(list(
  provenance = provenance("randomLCA", "1.1.5", data_paths[2],
                          "randomLCA(dentistry patterns, freq, nclass = 2, random = TRUE, constload = FALSE, quadpoints = 61, penalty = 0)"),
  log_likelihood = references$dentistry$randomlca_log_likelihood),
  "fmm-categorical-randomlca.json")
