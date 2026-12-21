# Writes fixtures/fmm-categorical-blocks-mplus.json from the kit
# equivalence/lca-level2/mplus/ (gitignored; the verification material of
# ledger row LCA-18) and copies the kit's third data set to
# tests/equivalence/data/.
#
# Mplus 9.1.1 (full licence), TYPE = TWOLEVEL MIXTURE on one row per subject
# and block (the subject the cluster, its class the between-level class
# variable, a within-level factor for the block and a between-level factor
# for the subject with equal loadings, block-specific thresholds through
# slopes on block dummies whose coefficients differ by class: random slopes
# of zero variance with class-specific means, User's Guide example 10.2;
# `input` says which of the kit's two inputs was collected), ESTIMATOR = ML, ALGORITHM =
# INTEGRATION with INTEGRATION = GAUSSHERMITE(20), STARTS = 20 4. The kit's
# mplus/make-inputs.R writes the inputs, mplus/run-all.sh runs them and
# mplus/collect.R reads the log likelihood, the number of free parameters
# and, from SAVEDATA: RESULTS, the estimates and standard errors of the NEW
# parameters that are fmm()'s parameters (eight digits).
#
# Cases: simulated_free (simulated-a, 3 blocks of 3 items, loadings per
# position), simulated_constant (simulated-b, 4 blocks of 2 items, Rasch
# loadings), simulated_missing (simulated-c: design C of the kit's
# generate.R, n = 1000, whole blocks missing for some subjects, loadings per
# position).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-categorical-blocks-mplus.R
kit <- file.path("equivalence", "lca-level2")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's Mplus references are present" =
            file.exists(file.path(kit, "mplus", "references.rds")))
references <- readRDS(file.path(kit, "mplus", "references.rds"))
data_paths <- file.path("tests", "equivalence", "data",
                        sprintf("fmm-categorical-blocks-simulated-%s.dat", c("a", "b", "c")))
invisible(file.copy(file.path(kit, "data", "simulated-c.dat"), data_paths[3L], overwrite = TRUE))
stopifnot("the kit's data are those of the tests" = all(vapply(1:2, \(index) {
  identical(unname(tools::md5sum(data_paths[index])),
            unname(tools::md5sum(file.path(kit, "data", sprintf("simulated-%s.dat",
                                                                c("a", "b")[index])))))
}, logical(1))))
jsonlite::write_json(list(
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/make-fmm-categorical-blocks-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_paths, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = "equivalence/lca-level2/mplus/<case>/<case>-<input>.inp, .out and results-<input>.est"),
  cases = lapply(references, \(case) {
    list(input = case$variant, log_likelihood = case$log_likelihood,
         n_parameters = case$n_free_mplus,
         n_clusters = case$n_clusters, n_observations = case$n_observations,
         final_stage_log_likelihoods = case$final_stage_log_likelihoods,
         estimates = as.list(case$estimates), standard_errors = as.list(case$standard_errors))
  })),
  file.path("tests", "equivalence", "fixtures", "fmm-categorical-blocks-mplus.json"),
  digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null")
