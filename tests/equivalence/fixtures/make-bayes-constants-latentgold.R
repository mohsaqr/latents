# Writes fixtures/bayes-constants-latentgold.json, the stored reference of the
# Latent GOLD comparisons in test-bayes-constants.R, from the full-precision
# `write=` files of equivalence/latentgold-bayes-constants/ (make-kit.R,
# run-kit.sh; files in returned/), and copies the kit's data to
# tests/equivalence/data/.
#
#   b01-b03  latent class model, 2 classes, 5 nominal items; b02 with 8 %
#            missing responses; b03 with latent = 2, categorical = 3
#   b04-b07  latent profile model, 2 classes, 3 continuous indicators, the
#            structures VVI, EEI, VVV and EEE; default constants
#   b08      2 continuous (VVI) and 2 nominal indicators, 8 % missing, latent
#            = 0.5, categorical = 2, variances = 3
#   b09      b04 with every constant 0 (maximum likelihood)
#
#   values  case, quantity, class (Latent GOLD's), indicator, indicator_2,
#           category, value at full precision
#   cases   case, data file, structure, the three constants
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-bayes-constants-latentgold.R

kit <- file.path("equivalence", "latentgold-bayes-constants")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/latentgold-bayes-constants/returned is restored" =
            dir.exists(file.path(kit, "returned")))
`%||%` <- function(x, y) if (is.null(x)) y else x
source(file.path(kit, "read-write.R"))
source(file.path(kit, "cases.R"))

data_dir <- file.path("tests", "equivalence", "data")
copies <- c(b01 = "bayes-lg-lca.dat", b02 = "bayes-lg-lca-missing.dat",
            b04 = "bayes-lg-lpa.dat", b08 = "bayes-lg-mixed.dat")
sources <- c(b01 = "b01", b02 = "b02", b03 = "b01", b04 = "b04", b05 = "b04", b06 = "b04",
             b07 = "b04", b08 = "b08", b09 = "b04")
data <- lapply(names(copies), \(name) {
  target <- file.path(data_dir, copies[[name]])
  stopifnot(file.copy(file.path(kit, "kit", paste0(name, ".dat")), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})

values <- do.call(rbind, lapply(names(bayes_cases), \(name) {
  case <- bayes_cases[[name]]
  data.frame(case = name, read_lg_write(file.path(kit, "returned", paste0(name, "_write.txt")),
                                        case$dependents, case$n_categories, case$structure))
}))
cases <- do.call(rbind, lapply(names(bayes_cases), \(name) {
  stored <- readRDS(file.path(kit, "kit", paste0(name, ".rds")))
  data.frame(case = name, data = copies[[sources[[name]]]],
             structure = bayes_cases[[name]]$structure,
             dependents = paste(bayes_cases[[name]]$dependents, collapse = " "),
             categorical = paste(names(bayes_cases[[name]]$n_categories), collapse = " "),
             latent = stored$latent, categorical_constant = stored$categorical,
             variances = stored$variances)
}))
content <- list(
  values = values, cases = cases,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-bayes-constants-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data,
    source = paste("equivalence/latentgold-bayes-constants (b01-b09), Latent GOLD 6.1 under",
                   "Wine, batch (lg61.exe <case>.lgs /b), posterior mode with the Bayes",
                   "constants of each case, tolerance 1e-14, 50 start sets; values from",
                   "the write= files at full precision")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "bayes-constants-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
