# Writes fixtures/known-class-latentgold.json, the stored reference of the
# Latent GOLD comparisons in test-known-class-growth-lta.R, from the Latent
# GOLD 6.1 listings of equivalence/latentgold-known-class/ (make-kit.R,
# run-kit.sh; listings in returned/), and copies the kit's data to
# tests/equivalence/data/.
#
#   k01  latent class growth, the known class g (1-3) and x on the class
#        logits: Class <- 1 + g + x; y <- 1 | Class + time | Class; y | Class
#   k02  the same with the trajectories free in every known class (known-class
#        dummies and their products with time as class-specific regressors)
#   k03  ex8.13's latent transition model: State[=0] <- 1 + g,
#        State <- 1 | State[-1] + g | State[-1], five binary items | State
#
#   fit         case, log likelihood, number of parameters, BIC, as printed
#               (Latent GOLD's likelihood is conditional on g)
#   parameters  case, term (Latent GOLD's label, spaces removed), estimate and
#               standard error as printed; reference categories left out
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-known-class-latentgold.R

kit <- file.path("equivalence", "latentgold-known-class")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/latentgold-known-class/returned is restored" = dir.exists(file.path(kit, "returned")))
source(file.path("equivalence", "latentgold-coverage", "compare-functions.R"))
cases <- c("k01", "k02", "k03")
listings <- stats::setNames(lapply(cases, \(name) {
  read_listing_any(file.path(kit, "returned", paste0(name, ".lst")))
}), cases)

fit <- do.call(rbind, lapply(cases, \(name) {
  listing <- listings[[name]]
  data.frame(case = name, log_likelihood = listing$log_likelihood,
             n_parameters = listing$n_parameters, bic = listing$bic)
}))
parameters <- do.call(rbind, lapply(cases, \(name) {
  data.frame(case = name, listings[[name]]$parameters)
}))

data_dir <- file.path("tests", "equivalence", "data")
copies <- c(k01 = "known-class-lg-growth.dat", k03 = "known-class-lg-lta.dat")
data <- lapply(names(copies), \(name) {
  target <- file.path(data_dir, copies[[name]])
  stopifnot(file.copy(file.path(kit, "kit", paste0(name, ".dat")), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})
content <- list(
  fit = fit, parameters = parameters,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-known-class-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data,
    source = paste("equivalence/latentgold-known-class (k01-k03), Latent GOLD 6.1 under Wine,",
                   "batch (lg61.exe <case>.lgs /b), ML (Bayes constants 0), tolerance 1e-12,",
                   "50 start sets")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "known-class-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
