# Writes mplus.json and randomlca.json of this folder, the data files
# tests/equivalence/data/fmm-blocks-coverage-<case>.dat and the Mplus inputs
# and outputs kept beside the fixtures, from the kit
# equivalence/fmm-blocks-coverage/ (gitignored; verification material of
# ledger row LCA-18).
#
# The data are two samples of the design whose coverage the help page of
# fmm() states (two profiles 0.55 and 0.45, four blocks of two binary items,
# Rasch loadings, subject factor variance 1.5, block factor variance 0.5):
# e001 with 2000 subjects (the first sample of the simulation, data seed
# 5001) and e8001 with 8000 (seed 15001), drawn in base R by the kit's
# generate.R.
#
# Mplus 9.1.1 (full licence): TYPE = TWOLEVEL MIXTURE RANDOM on one row per
# subject and block (the subject the cluster; the input of
# fixtures/make-fmm-categorical-blocks-mplus.R), ALGORITHM = INTEGRATION,
# INTEGRATION = GAUSSHERMITE(20), started at the generating values with
# STARTS = 0, once with ESTIMATOR = ML and INFORMATION = OBSERVED and once
# with ESTIMATOR = MLR. The kit's run-mplus.sh runs the inputs and
# collect.R reads, from SAVEDATA: RESULTS, the estimates and standard errors
# of the NEW parameters that are fmm()'s parameters (eight digits).
#
# randomLCA 1.1.5 (Beath, 2017), e001: its fitting routine
# fitAdaptRandom2(constload = TRUE, level2size = 2, penalty = 0, 21 adaptive
# Gauss-Hermite points) started at the maximum (randomLCA() takes no starting
# values) with calcSE = TRUE: nlm code 1, the estimates not moved; the
# standard errors are the delta method's from the inverse of its Hessian, on
# fmm()'s scale (the transform of fixtures/make-fmm-categorical-blocks.R).
#
# Run from the package root, after the kit's collect.R:
#   Rscript tests/equivalence/fixtures/fmm-blocks-coverage/make-references.R
kit <- file.path("equivalence", "fmm-blocks-coverage")
folder <- file.path("tests", "equivalence", "fixtures", "fmm-blocks-coverage")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's references are present" = file.exists(file.path(kit, "references.rds")))
source(file.path(kit, "generate.R"))
references <- readRDS(file.path(kit, "references.rds"))[c("e001", "e8001")]
data_paths <- vapply(names(references), function(name) {
  path <- file.path("tests", "equivalence", "data", sprintf("fmm-blocks-coverage-%s.dat", name))
  utils::write.table(generate_blocks(references[[name]]$n, references[[name]]$seed, designs$E), path,
                     row.names = FALSE, quote = FALSE)
  path
}, character(1))
invisible(lapply(names(references), function(name) {
  files <- sprintf("%s-%s.%s", name, rep(c("ml", "mlr"), each = 2L), c("inp", "out"))
  file.copy(file.path(kit, "mplus", name, files), file.path(folder, files), overwrite = TRUE)
}))
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
described <- function(paths) {
  lapply(unname(paths), function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}
jsonlite::write_json(list(
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/fmm-blocks-coverage/make-references.R",
    generated_at = stamp, data = described(data_paths),
    source = "tests/equivalence/fixtures/fmm-blocks-coverage/<case>-ml.inp, -ml.out, -mlr.inp, -mlr.out; the RESULTS files in the kit equivalence/fmm-blocks-coverage/mplus/"),
  cases = lapply(references, function(case) {
    list(n = case$n, data_seed = case$seed, log_likelihood = case$ml$log_likelihood,
         log_likelihood_mlr = case$mlr$log_likelihood,
         scaling_correction = case$mlr$scaling_correction, n_parameters = case$ml$n_parameters,
         n_clusters = case$ml$n_clusters, estimates = as.list(case$ml$estimates),
         standard_errors = as.list(case$ml$standard_errors),
         estimates_mlr = as.list(case$mlr$estimates),
         standard_errors_mlr = as.list(case$mlr$standard_errors))
  })),
  file.path(folder, "mplus.json"), digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null")
jsonlite::write_json(list(
  provenance = list(
    program = "randomLCA", version = references$e001$randomlca$version,
    generated_by = "tests/equivalence/fixtures/fmm-blocks-coverage/make-references.R",
    generated_at = stamp, data = described(data_paths["e001"]),
    source = "equivalence/fmm-blocks-coverage/randomlca.R"),
  cases = list(e001 = with(references$e001$randomlca, list(
    log_likelihood = log_likelihood, estimates = as.list(estimates),
    standard_errors = as.list(standard_errors))))),
  file.path(folder, "randomlca.json"), digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null")
