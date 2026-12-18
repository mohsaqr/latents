# Writes two stored references of test-lta-random-intercept.R from the kit
# equivalence/ri-lta (its README: the model, the data sets, each program's
# parameters and the kit's canonical form):
#
#   fixtures/lta-random-intercept-latentgold.json   Latent GOLD 6.1 Syntax
#       runs of the kit (latentgold/make-kit.R, run.sh, parse.R) on the
#       simulated data sets a to e: the random-intercept model on 50
#       Gauss-Hermite nodes with standard errors from the observed
#       information and, in a second run, robust ones; and the model without
#       the intercept. Estimates are the full-precision values of Latent
#       GOLD's write file. Tables `fit` (dataset, log_likelihood,
#       n_parameters, n_cases, plain_log_likelihood) and `parameter` (dataset,
#       quantity, value, se, se_robust) in the canonical form: states by
#       decreasing mean intercept (`rank1` the highest), loadings with a
#       positive sum, the chain as probabilities.
#   fixtures/lta-random-intercept-published.json   the mood example of Muthen
#       and Asparouhov (2022): the values printed in the Mplus outputs the
#       authors posted (kit: mplus-mood/statmodel, PROVENANCE.md with the
#       URLs and checksums), three decimals. Table `value` (model, quantity,
#       value, se); model `ri_lta` or `lta`.
#
# and the data set data/lta-random-intercept-mood.csv (494 persons, four
# occasions, two binary items; the posted frequency table, one row per person
# and occasion). The simulated data sets are copied by
# make-lta-random-intercept-mplus.R.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-lta-random-intercept-references.R
kit <- file.path("equivalence", "ri-lta")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists(kit))
data_path <- function(dataset) {
  file.path("tests", "equivalence", "data", sprintf("lta-random-intercept-%s.csv", dataset))
}
hashes <- function(datasets) {
  lapply(data_path(datasets), \(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", name),
                       auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
generated_by <- "tests/equivalence/fixtures/make-lta-random-intercept-references.R"

# ---- Latent GOLD ------------------------------------------------------------
datasets <- c("a", "b", "c", "d", "e")
stopifnot("the simulated data sets are copied first (make-lta-random-intercept-mplus.R)" =
            all(file.exists(data_path(datasets))))
latentgold <- utils::read.csv(file.path(kit, "latentgold", "reference.csv"))
fit_value <- function(case, quantity) {
  row <- latentgold$case == case & latentgold$form == "fit" & latentgold$quantity == quantity
  stopifnot("one fit value per case" = sum(row) == 1L)
  latentgold$value[row]
}
fit <- do.call(rbind, lapply(datasets, \(dataset) {
  case <- paste0(dataset, "_ri50")
  data.frame(dataset = dataset, log_likelihood = fit_value(case, "loglik"),
             n_parameters = fit_value(case, "n_parameters"),
             n_cases = fit_value(case, "n_cases"),
             plain_log_likelihood = fit_value(paste0(dataset, "_lta"), "loglik"))
}))
parameter <- do.call(rbind, lapply(datasets, \(dataset) {
  rows <- function(suffix) {
    latentgold[latentgold$case == paste0(dataset, suffix) & latentgold$form == "canonical", ]
  }
  standard <- rows("_ri50")
  robust <- rows("_ri50_robust")
  robust <- robust[match(standard$quantity, robust$quantity), ]
  stopifnot("the robust run is at the same estimates" =
              max(abs(standard$value - robust$value)) < 1e-9)
  data.frame(dataset = dataset, quantity = standard$quantity, value = standard$value,
             se = standard$se, se_robust = robust$se)
}))
row.names(parameter) <- NULL
write_fixture(
  list(provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generated_by,
    generated_at = format(Sys.Date()), data = hashes(datasets),
    source = paste(
      "equivalence/ri-lta/latentgold/reference.csv, cases <dataset>_ri50,",
      "<dataset>_ri50_robust and <dataset>_lta (kit/<case>.lgs, returned/<case>.lst and",
      "<case>_write.txt): quadrature nodes=50, 100 start sets, tolerance 1e-10, all Bayes",
      "constants 0; data set c with missing includeall.")),
    fit = fit, parameter = parameter),
  "lta-random-intercept-latentgold.json")

# ---- the published mood example ----------------------------------------------
stopifnot(file.copy(file.path(kit, "mplus-mood", "mood.csv"), data_path("mood"),
                    overwrite = TRUE))
mood <- utils::read.csv(file.path(kit, "mplus-mood", "reference.csv"))
write_fixture(
  list(provenance = list(
    program = "Mplus (the authors' posted output)", version = "Mpdev 2/5/2020",
    generated_by = generated_by, generated_at = format(Sys.Date()), data = hashes("mood"),
    source = paste(
      "Muthen & Asparouhov (2022), Latent transition analysis with random intercepts",
      "(RI-LTA), Psychological Methods 27(1), 1-16, doi:10.1037/met0000370; outputs posted",
      "at https://www.statmodel.com/RI-LTA.shtml, kept verbatim in",
      "equivalence/ri-lta/mplus-mood/statmodel (ri-lta.out: MLR, integration = 30;",
      "regular-lta.out), read by equivalence/ri-lta/mplus-mood/build.R.")),
    value = mood[c("model", "quantity", "value", "se")]),
  "lta-random-intercept-published.json")
