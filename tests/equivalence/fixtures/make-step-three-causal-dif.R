# Writes fixtures/step-three-causal-dif.json, the stored references of
# test-step-three-causal-dif.R, from the runs of the kit
# equivalence/step-three-causal-dif/ (ledger rows STEP-11 and STEP-12), and
# copies the kit's data to tests/equivalence/data/step-three-causal-dif-<case>.csv.
#
#   Latent GOLD 6.1   Step3 syntax on latents' posteriors (`posterior =`).
#                     STEP-12: `latent Cluster propensity = (prop1 ..)` with
#                     latents' propensities, `step3 modal bch` (a weight for
#                     each class) and `step3 modal bch bray` (one weight),
#                     and the plain BCH model; class means of y with
#                     model-based and robust standard errors.
#                     STEP-11: `step3 modal ml` with `Cluster <- 1 + z + g`
#                     and `dif = g`, and without it; logits against the last
#                     class. Four decimals.
#
# Run from the package root after the kit's run-kit.sh:
#   Rscript tests/equivalence/fixtures/make-step-three-causal-dif.R
kit <- file.path("equivalence", "step-three-causal-dif")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit has been run" = dir.exists(file.path(kit, "returned")))
pkgload::load_all(".", quiet = TRUE)
source(file.path(kit, "common.R"))
source(file.path(kit, "parse.R"))
data_dir <- file.path("tests", "equivalence", "data")
data_files <- vapply(causal_cases, function(case) {
  path <- file.path(data_dir, sprintf("step-three-causal-dif-%s.csv", case))
  utils::write.csv(causal_case(case)$data, path, row.names = FALSE)
  path
}, character(1))
inputs <- unname(lapply(data_files, function(path) {
  list(path = path, sha256 = unname(tools::sha256sum(path)))
}))
listing <- function(name) file.path(kit, "returned", "latentgold", paste0(name, ".lst"))
errors_of <- function(robust) if (robust) "robust" else "model-based"

means <- do.call(rbind, lapply(c("c1", "c2"), function(case) {
  do.call(rbind, lapply(c("class", "bray", "none"), function(ipw) {
    do.call(rbind, lapply(c(FALSE, TRUE), function(robust) {
      parsed <- lg_class_means(listing(sprintf("%s_%s%s", case, ipw, if (robust) "_robust" else "")))
      data.frame(case = case, ipw = ipw, standard_errors = errors_of(robust), class = parsed$class,
                 estimate = parsed$estimate, standard_error = parsed$standard_error,
                 tolerance_estimate = half_unit(parsed$estimate_text) + 1e-8,
                 tolerance_error = half_unit(parsed$standard_error_text) + 1e-8)
    }))
  }))
}))
membership <- do.call(rbind, lapply(c("d1", "d2"), function(case) {
  do.call(rbind, lapply(c("dif", "pooled"), function(model) {
    do.call(rbind, lapply(c(FALSE, TRUE), function(robust) {
      parsed <- lg_membership(listing(sprintf("%s_%s%s", case, model, if (robust) "_robust" else "")))
      data.frame(case = case, model = model, standard_errors = errors_of(robust),
                 class = parsed$class,
                 term = ifelse(parsed$term == "1", "(Intercept)", parsed$term),
                 estimate = parsed$estimate, standard_error = parsed$standard_error,
                 tolerance_estimate = half_unit(parsed$estimate_text) + 1e-8,
                 tolerance_error = half_unit(parsed$standard_error_text) + 1e-8,
                 log_likelihood = attr(parsed, "log_likelihood"))
    }))
  }))
}))
fixture <- list(
  provenance = list(
    program = "Latent GOLD", version = "Latent GOLD 6.1 (Wine)",
    generated_by = "tests/equivalence/fixtures/make-step-three-causal-dif.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    kit = "equivalence/step-three-causal-dif",
    kit_inputs = readLines(file.path(kit, "returned", "INPUTS.md5"))),
  means = means, membership = membership)
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "step-three-causal-dif.json"),
                     digits = NA, pretty = TRUE, auto_unbox = TRUE)
cat("means:", nrow(means), " membership:", nrow(membership), "\n")
