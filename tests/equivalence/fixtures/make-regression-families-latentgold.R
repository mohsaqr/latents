# Writes fixtures/regression-families-latentgold.json, the stored reference of
# test-regression-families-latentgold.R, from the Latent GOLD 6.1 listings of
# the kit equivalence/latentgold-regression-families/ (README.md there: the
# cases, how Latent GOLD states each family, the tolerances declared before
# running), and copies each case's data to
# tests/equivalence/data/latentgold-regression-<case>.dat.
#
#   cases       case, the latents call (family, classes, formula, censoring,
#               variance, inflation, inflation_covariates, trajectory) and
#               the Latent GOLD form (lg)
#   fit         case, log likelihood and number of parameters, as printed
#   parameters  case, lhs, term, by, coef, se: every free estimate printed
#               under Regression Parameters and Variances ("variance" in
#               term: a residual variance or an NB2 dispersion)
#   sizes       case, latent, class, size, se: the Profile's class sizes
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-regression-families-latentgold.R

kit <- file.path("equivalence", "latentgold-regression-families")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the Latent GOLD kit is restored" = dir.exists(file.path(kit, "returned")))
source(file.path(kit, "listing.R"))
cases <- readRDS(file.path(kit, "kit", "cases.rds"))
lines <- lapply(stats::setNames(names(cases), names(cases)), \(name)
  listing_lines(file.path(kit, "returned", paste0(name, ".lst"))))

specification <- do.call(rbind, lapply(names(cases), \(name) {
  case <- cases[[name]]
  field <- \(value) if (is.null(value)) NA else value
  data.frame(case = name, family = case$family, classes = case$classes, formula = case$formula,
             censoring = field(case$censoring), variance = field(case$variance),
             inflation = field(case$inflation), inflation_covariates = field(case$inflation_covariates),
             trajectory = isTRUE(case$trajectory), lg = case$lg)
}))
fit <- do.call(rbind, lapply(names(cases), \(name) data.frame(
  case = name, log_likelihood = listing_value(lines[[name]], "Log-likelihood (LL)"),
  n_parameters = listing_value(lines[[name]], "Number of parameters (Npar)"))))
parameters <- do.call(rbind, lapply(names(cases), \(name) {
  rows <- listing_parameters(lines[[name]])
  cbind(case = name, rows[!is.na(rows$se), ])
}))
sizes <- do.call(rbind, lapply(names(cases), \(name) cbind(case = name, listing_sizes(lines[[name]]))))

targets <- file.path("tests", "equivalence", "data", sprintf("latentgold-regression-%s.dat", names(cases)))
stopifnot(file.copy(file.path(kit, "kit", sprintf("%s.dat", names(cases))), targets, overwrite = TRUE))
content <- list(
  cases = specification, fit = fit, parameters = parameters, sizes = sizes,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-regression-families-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = unname(lapply(targets, \(target) list(path = target, sha256 = unname(tools::sha256sum(target))))),
    source = paste("equivalence/latentgold-regression-families: Latent GOLD 6.1 Syntax under Wine, ML (Bayes",
                   "constants 0), tolerance 1e-12, 50 start sets, dummy-first coding: returned/<case>.lst")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "regression-families-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
