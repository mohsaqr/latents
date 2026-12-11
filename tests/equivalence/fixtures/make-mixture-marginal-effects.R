# Writes fixtures/mixture-marginal-effects.json, the stored references of
# test-mixture-marginal-effects.R, from the runs of the kit
# equivalence/mixture-marginal-effects/ (ledger row REG-15), and copies the
# kit's data to tests/equivalence/data/mixture-marginal-effects.csv.
#
#   Latent GOLD 6.1   `y <- 1 | Cluster + x1 | Cluster + f | Cluster`
#                     (`y | Cluster` for the gaussian), output option
#                     `marginaleffects`: Average Marginal Effects and Marginal
#                     Estimated Values with model-based and robust standard
#                     errors, four decimals. Gaussian, Poisson and binomial
#                     (`exposure = trials`) outcomes.
#
# Run from the package root after the kit's run-kit.sh:
#   Rscript tests/equivalence/fixtures/make-mixture-marginal-effects.R
kit <- file.path("equivalence", "mixture-marginal-effects")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit has been run" = dir.exists(file.path(kit, "returned")))
source(file.path(kit, "common.R"))
source(file.path(kit, "parse.R"))
path <- file.path("tests", "equivalence", "data", "mixture-marginal-effects.csv")
utils::write.csv(marginal_data(), path, row.names = FALSE)
rows <- do.call(rbind, lapply(marginal_analyses$name, function(analysis) {
  do.call(rbind, lapply(c(FALSE, TRUE), function(robust) {
    parsed <- lg_marginal(file.path(kit, "returned", "latentgold",
                                    sprintf("%s%s.lst", analysis, if (robust) "_robust" else "")))
    data.frame(analysis = analysis, standard_errors = if (robust) "robust" else "model-based",
               parsed[c("table", "predictor", "level", "class", "estimate", "standard_error")],
               tolerance_estimate = half_unit(parsed$estimate_text) + 1e-8,
               tolerance_error = half_unit(parsed$standard_error_text) + 1e-8)
  }))
}))
fixture <- list(
  provenance = list(
    program = "Latent GOLD", version = "Latent GOLD 6.1 (Wine)",
    generated_by = "tests/equivalence/fixtures/make-mixture-marginal-effects.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = path, sha256 = unname(tools::sha256sum(path)))),
    kit = "equivalence/mixture-marginal-effects",
    kit_inputs = readLines(file.path(kit, "returned", "INPUTS.md5"))),
  analyses = marginal_analyses, rows = rows)
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "mixture-marginal-effects.json"),
                     digits = NA, pretty = TRUE, auto_unbox = TRUE)
cat("rows:", nrow(rows), "\n")
print(table(rows$analysis, rows$table))
