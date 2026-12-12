# Writes fixtures/growth-two-part-mplus-normal.json, the stored Mplus reference
# of positive = "normal" in test-growth-two-part.R: an Mplus 9.1.1 Demo run of a
# one-class two-part growth model with DATA TWOPART and TRANSFORM = NONE, so
# the positive amounts themselves are normal (not truncated at zero) and a
# zero is a missing amount. tp3.dat (500 persons, three occasions), a random
# intercept in each part (correlated), one residual variance, 15 integration
# points, MLR.
#
#   fit         log likelihood (of the binary indicators and the amounts), free
#               parameters, as printed
#   parameters  key, Mplus's estimate and standard error as printed
#
# Mplus's binary part has one threshold: latents' binary intercept is minus it.
# The run is in the kit equivalence/growth-two-part/mplus/ (tp3-none.inp, .out).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-growth-two-part-mplus-normal.R

kit <- file.path("equivalence", "growth-two-part")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/growth-two-part is restored" = dir.exists(kit))

keys <- c("Thresholds|BIN1$1" = "threshold", "Means|SU" = "coefficients|binary|time",
          "Means|IY" = "coefficients|continuous|(Intercept)",
          "Means|SY" = "coefficients|continuous|time",
          "Variances|IU" = "random|binary|Variance",
          "Variances|IY" = "random|continuous|Variance",
          "IU.WITH|IY" = "random|binary ~ continuous|Covariance",
          "Residual.Variances|CONT1" = "residual_variance")
output <- MplusAutomation::readModels(file.path(kit, "mplus", "tp3-none.out"),
                                      what = c("summaries", "parameters"), quiet = TRUE)
p <- output$parameters$unstandardized
# A fixed parameter prints a standard error of 0; the residual variance, held
# equal over the occasions, is printed once per occasion.
p <- subset(p, se > 0)
p$key <- unname(keys[paste(p$paramHeader, toupper(p$param), sep = "|")])
parameters <- subset(p, !is.na(key), select = c("key", "est", "se"))
names(parameters) <- c("key", "estimate", "se")
rownames(parameters) <- NULL
summaries <- output$summaries
stopifnot("every free parameter has a key" = nrow(parameters) == summaries$Parameters,
          "the keys are distinct" = !anyDuplicated(parameters$key))

target <- file.path("tests", "equivalence", "data", "growth-two-part-tp3.dat")
stopifnot("the data of the run are the test's data" =
            identical(unname(tools::sha256sum(target)),
                      unname(tools::sha256sum(file.path(kit, "data", "tp3.dat")))))
content <- list(
  fit = data.frame(run = "tp3-none", data = "tp3.dat", log_likelihood = summaries$LL,
                   n_parameters = summaries$Parameters),
  parameters = parameters,
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-growth-two-part-mplus-normal.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("Mplus 9.1.1 Demo run tp3-none of the kit equivalence/growth-two-part/mplus",
                   "(DATA TWOPART with TRANSFORM = NONE, one class, ALGORITHM = INTEGRATION,",
                   "INTEGRATION = 15, estimator MLR) on data simulated by",
                   "equivalence/growth-two-part/simulate-data.R")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-two-part-mplus-normal.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
