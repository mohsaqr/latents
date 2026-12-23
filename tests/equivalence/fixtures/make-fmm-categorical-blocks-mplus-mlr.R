# Writes fixtures/fmm-categorical-blocks-mplus-mlr.json from the kit
# equivalence/fmm-inference/blocks-mlr/ (gitignored; verification material of
# ledger row LCA-18).
#
# Mplus 9.1.1 (full licence), the TYPE = TWOLEVEL MIXTURE RANDOM inputs of
# fixtures/make-fmm-categorical-blocks-mplus.R (one row per subject and
# block, the subject the cluster) with ESTIMATOR = MLR in place of ML:
# ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(20), STARTS = 20 4. The
# sandwich of MLR has the subjects (Mplus's clusters) as its units, as
# vcov(fit, type = "robust") has the rows of fmm()'s data. The kit's
# blocks-mlr/run-all.sh runs the inputs and blocks-mlr/collect.R reads the
# log likelihood, the scaling correction factor, the number of free
# parameters and, from SAVEDATA: RESULTS, the estimates and standard errors
# of the NEW parameters that are fmm()'s parameters (eight digits).
#
# Cases: simulated_free (simulated-a, 3 blocks of 3 items, loadings per
# position) and simulated_constant (simulated-b, 4 blocks of 2 items, Rasch
# loadings), the data of the ML comparison.
#
# Run from the package root, after the kit's collect.R:
#   Rscript tests/equivalence/fixtures/make-fmm-categorical-blocks-mplus-mlr.R [output folder]
kit <- file.path("equivalence", "fmm-inference", "blocks-mlr")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's Mplus references are present" = file.exists(file.path(kit, "references.rds")))
arguments <- commandArgs(trailingOnly = TRUE)
folder <- if (length(arguments) >= 1L) arguments[[1L]] else file.path("tests", "equivalence", "fixtures")
dir.create(folder, showWarnings = FALSE, recursive = TRUE)
references <- readRDS(file.path(kit, "references.rds"))
data_paths <- file.path("tests", "equivalence", "data",
                        sprintf("fmm-categorical-blocks-simulated-%s.dat", c("a", "b")))
jsonlite::write_json(list(
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/make-fmm-categorical-blocks-mplus-mlr.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_paths, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = "equivalence/fmm-inference/blocks-mlr/<case>/<case>-mlr.inp, .out and results-mlr.est"),
  cases = lapply(references, \(case) {
    list(estimator = "MLR", log_likelihood = case$log_likelihood,
         scaling_correction = case$scaling_correction, n_parameters = case$n_parameters,
         n_clusters = case$n_clusters, n_observations = case$n_observations,
         estimates = as.list(case$estimates), standard_errors = as.list(case$standard_errors))
  })),
  file.path(folder, "fmm-categorical-blocks-mplus-mlr.json"),
  digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null")
