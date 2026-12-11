# Writes fixtures/step-three-lanza.json, the stored references of
# test-step-three-lanza.R, from the runs of the kit
# equivalence/step-three-lanza/ (ledger row STEP-04). Its data are those of
# step-three-causal-dif's case c1 (data/step-three-causal-dif-c1.csv).
#
#   Latent GOLD 6.1   the step-one latent class model with the distal outcome
#                     y as a covariate of class membership (`Cluster <- 1 +
#                     y`, and `Cluster <- 1 + y + y2` with y2 = y^2), output
#                     `profile = LTB`: class means and variances of y with
#                     their standard errors and Wald test, four decimals.
#
# Mplus 9.1.1 no longer offers AUXILIARY = (DCON) or (DCAT) ("The
# DCONTINUOUS/DCATEGORICAL type in the AUXILIARY option is no longer
# available"), so it is not a reference here.
#
# Run from the package root after the kit's run-kit.sh:
#   Rscript tests/equivalence/fixtures/make-step-three-lanza.R
kit <- file.path("equivalence", "step-three-lanza")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit has been run" = dir.exists(file.path(kit, "returned")))
half_unit <- function(text) {
  decimals <- nchar(sub("^[^.]*[.]?", "", sub("e.*$", "", text)))
  0.5 * 10^-decimals
}
read_ltb <- function(model) {
  lines <- readLines(file.path(kit, "returned", "latentgold", paste0(model, ".lst")),
                     warn = FALSE, encoding = "latin1")
  lines <- sub("\r$", "", iconv(lines, "latin1", "UTF-8", sub = ""))
  start <- grep("^Profile-LTB", lines)[[1L]]
  block <- strsplit(lines[start + seq_len(4L)], "\t", fixed = TRUE)
  mean_row <- trimws(block[[4L]])
  ll <- grep("^Log-likelihood \\(LL\\)", lines, value = TRUE)
  data.frame(model = model, class = 1:2,
             estimate = as.numeric(mean_row[c(2L, 4L)]),
             standard_error = as.numeric(mean_row[c(3L, 5L)]),
             tolerance_estimate = half_unit(mean_row[c(2L, 4L)]) + 1e-8,
             tolerance_error = half_unit(mean_row[c(3L, 5L)]) + 1e-8,
             wald = as.numeric(mean_row[[6L]]),
             log_likelihood = as.numeric(strsplit(ll[[1L]], "\t")[[1L]][[2L]]))
}
means <- rbind(read_ltb("ltb_linear"), read_ltb("ltb_quadratic"))
path <- file.path("tests", "equivalence", "data", "step-three-causal-dif-c1.csv")
fixture <- list(
  provenance = list(
    program = "Latent GOLD", version = "Latent GOLD 6.1 (Wine)",
    generated_by = "tests/equivalence/fixtures/make-step-three-lanza.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = path, sha256 = unname(tools::sha256sum(path)))),
    kit = "equivalence/step-three-lanza",
    kit_inputs = readLines(file.path(kit, "returned", "INPUTS.md5"))),
  means = means)
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures", "step-three-lanza.json"),
                     digits = NA, pretty = TRUE, auto_unbox = TRUE)
print(means)
