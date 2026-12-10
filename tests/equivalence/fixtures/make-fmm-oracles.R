# Writes the stored references of test-fmm.R from the factor mixture oracles
# kept in equivalence/fmm-oracles/ (gathered 2026-12-10, before latents fitted
# these models; see its README.md), and copies their data files to
# tests/equivalence/data/:
#
#   fixtures/fmm-pgmm.json      pgmm 1.2.8: log likelihood, parameter count and
#                               BIC of the mixtures of factor analysers CCU,
#                               CUU, UCU and UUU (K = 1, 2; q = 1, 2), and the
#                               implied class proportions, means and
#                               covariances at K = 2 (r/r-fit.csv, r/r-results.csv)
#   fixtures/fmm-openmx.json    OpenMx 2.22.11 (50 starts): log likelihood,
#                               parameter count and BIC of Clark et al.'s
#                               factor mixture models and the mixtures of
#                               factor analysers on one_factor (r/r-fit.csv)
#   fixtures/fmm-mplus.json     Mplus 9.1.1 Demo: fit and every parameter of
#                               the one_factor runs the test compares, at the
#                               eight digits of SAVEDATA: RESULTS
#                               (mplus/mplus-fit.csv, mplus/mplus-results.csv)
#   fixtures/fmm-mplus-ug.json  The Mplus User's Guide (Mplus 8) outputs of
#                               examples 7.17 and 7.26, as published (three
#                               printed decimals)
#
# The oracle grid numbers Clark et al.'s models as latents did before
# 2026-12-10 (fmm-oracles/README.md, "Labels"); each fixture row keeps the
# grid's label in `grid_model` and gives fmm()'s name in `model`.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-fmm-oracles.R

oracle_dir <- file.path("equivalence", "fmm-oracles")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/fmm-oracles is restored" = dir.exists(oracle_dir))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")

# The grid's Clark labels and fmm()'s (fmm-oracles/README.md).
grid_to_fmm <- c("FMM-1" = "FMM-1", "FMM-2" = "FMM-2E", "FMM-3" = "FMM-2",
                 "FMM-4" = "FMM-3", "FMM-5" = "FMM-4", "FMM-5R" = "FMM-4R")
rename_model <- function(model) {
  renamed <- unname(grid_to_fmm[model])
  ifelse(is.na(renamed), model, renamed)
}

copy_data <- function(from, to) {
  target <- file.path(data_dir, to)
  stopifnot(file.copy(from, target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
}
inputs <- list(
  one_factor = copy_data(file.path(oracle_dir, "data", "one_factor.csv"), "fmm-one_factor.csv"),
  two_factor = copy_data(file.path(oracle_dir, "data", "two_factor.csv"), "fmm-two_factor.csv"),
  ex7.17 = copy_data(file.path(oracle_dir, "mplus", "ug", "ex7.17.dat"), "fmm-ex7.17.dat"),
  ex7.26 = copy_data(file.path(oracle_dir, "mplus", "ug", "ex7.26.dat"), "fmm-ex7.26.dat"))

stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
provenance <- function(program, version, data, source) {
  list(program = program, version = version,
       generated_by = "tests/equivalence/fixtures/make-fmm-oracles.R",
       generated_at = stamp, data = unname(data), source = source)
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path(fixture_dir, name), auto_unbox = TRUE,
                       digits = NA, pretty = TRUE, na = "null")
}

r_fit <- utils::read.csv(file.path(oracle_dir, "r", "r-fit.csv"), stringsAsFactors = FALSE)
r_results <- utils::read.csv(file.path(oracle_dir, "r", "r-results.csv"), stringsAsFactors = FALSE)
fit_columns <- c("dataset", "model", "K", "q", "log_likelihood", "n_parameters", "bic")
mfa <- paste0("MFA-", c("CCU", "CUU", "UCU", "UUU"))

# pgmm: the four mixtures of factor analysers that are latents' structures.
pgmm_fit <- subset(r_fit, program == "pgmm" & model %in% mfa, select = fit_columns)
pgmm_version <- unique(subset(r_fit, program == "pgmm")$package_version)
stopifnot("one pgmm version" = length(pgmm_version) == 1L,
          "pgmm rows at K = 1 and 2, q = 1 and 2" = nrow(pgmm_fit) >= 24L)
pgmm_moments <- subset(r_results, program == "pgmm" & model %in% mfa & K == 2L &
                         parameter_type %in% c("class_proportion", "implied_mean",
                                               "implied_covariance"),
                       select = c("dataset", "model", "q", "parameter_type", "class",
                                  "indicator", "estimate"))
write_fixture(list(fit = pgmm_fit, moments = pgmm_moments,
                   provenance = provenance("pgmm", pgmm_version, inputs[c("one_factor", "two_factor")],
                                           "equivalence/fmm-oracles/r/run-pgmm.R -> r/r-fit.csv, r/r-results.csv")),
              "fmm-pgmm.json")

# OpenMx: the best of 50 starts ("OpenMx") and, where that best is an improper
# or spurious small-class maximum, the best regular solution ("OpenMx-regular").
openmx_fit <- subset(r_fit, program %in% c("OpenMx", "OpenMx-regular") & dataset == "one_factor" &
                       K == 2L & q == 1L, select = c("program", fit_columns))
openmx_fit$grid_model <- openmx_fit$model
openmx_fit$model <- rename_model(openmx_fit$model)
openmx_version <- unique(subset(r_fit, program %in% c("OpenMx", "OpenMx-regular"))$package_version)
stopifnot("one OpenMx version" = length(openmx_version) == 1L)
write_fixture(list(fit = openmx_fit,
                   provenance = provenance("OpenMx", openmx_version, inputs["one_factor"],
                                           "equivalence/fmm-oracles/r/run-openmx.R -> r/r-fit.csv")),
              "fmm-openmx.json")

# Mplus 9.1.1 Demo runs of this kit.
mplus_fit <- utils::read.csv(file.path(oracle_dir, "mplus", "mplus-fit.csv"), stringsAsFactors = FALSE)
mplus_results <- utils::read.csv(file.path(oracle_dir, "mplus", "mplus-results.csv"),
                                 stringsAsFactors = FALSE)
runs <- c("onefactor-mfa-ccu-k2-ml", "onefactor-mfa-cuu-k2-ml", "onefactor-mfa-ucu-k2-ml",
          "onefactor-fmm-1-k2-ml", "onefactor-fmm-2-k2-ml", "onefactor-fmm-3-k2-ml",
          "onefactor-fmm-4-k2-ml", "onefactor-fmm-3-k2-mlr", "onefactor-cfa-1class-k1-ml")
demo_fit <- subset(mplus_fit, run %in% runs,
                   select = c("run", "dataset", "model", "K", "estimator", "log_likelihood",
                              "n_parameters", "bic", "scaling_correction", "precision",
                              "mplus_version"))
demo_results <- subset(mplus_results, run %in% runs,
                       select = c("run", "model", "parameter_type", "class", "factor", "indicator",
                                  "estimate", "se", "precision"))
stopifnot("every Mplus run found" = setequal(demo_fit$run, runs),
          "eight-digit values" = all(demo_fit$precision == "savedata"),
          "one Mplus version" = length(unique(demo_fit$mplus_version)) == 1L)
demo_fit$grid_model <- demo_fit$model
demo_fit$model <- rename_model(demo_fit$model)
demo_results$grid_model <- demo_results$model
demo_results$model <- rename_model(demo_results$model)
write_fixture(list(fit = demo_fit[setdiff(names(demo_fit), c("precision", "mplus_version"))],
                   parameters = demo_results,
                   provenance = provenance("Mplus", unique(demo_fit$mplus_version), inputs["one_factor"],
                                           "equivalence/fmm-oracles/mplus/run.R, parse.R -> mplus-fit.csv, mplus-results.csv (runs/<run>.out)")),
              "fmm-mplus.json")

# The User's Guide outputs (Mplus 8), as published.
ug_runs <- c("ex7.17", "ex7.26")
ug_fit <- subset(mplus_fit, run %in% ug_runs,
                 select = c("run", "model", "K", "estimator", "log_likelihood", "n_parameters",
                            "bic", "scaling_correction"))
ug_results <- subset(mplus_results, run %in% ug_runs,
                     select = c("run", "model", "parameter_type", "class", "factor", "indicator",
                                "estimate", "se"))
ug_version <- unique(subset(mplus_fit, run %in% ug_runs)$mplus_version)
stopifnot("both examples found" = setequal(ug_fit$run, ug_runs), "one Mplus version" = length(ug_version) == 1L)
ug_fit$grid_model <- ug_fit$model
ug_fit$model <- rename_model(ug_fit$model)
ug_results$grid_model <- ug_results$model
ug_results$model <- rename_model(ug_results$model)
write_fixture(list(fit = ug_fit, parameters = ug_results,
                   provenance = provenance("Mplus", ug_version, inputs[ug_runs],
                                           "Mplus User's Guide examples 7.17 and 7.26 (equivalence/fmm-oracles/mplus/ug/, parsed by mplus/parse.R)")),
              "fmm-mplus-ug.json")
