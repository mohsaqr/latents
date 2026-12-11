# Writes fixtures/known-class-mplus.json, the stored reference of the Mplus
# comparisons in test-known-class-growth-lta.R, and copies the data the models
# were fitted to into tests/equivalence/data/:
#
#   ex8.8, ex8.13   Mplus 9.1.1 reruns of User's Guide examples 8.8 (growth
#                   mixture with a known class, MLR) and 8.13 part 2 (latent
#                   transition model with a known class, PARAMETERIZATION =
#                   PROBABILITY, ML) at tight convergence (LOGCRITERION 1e-10,
#                   RLOGCRITERION 1e-12, MCONVERGENCE 1e-9), kept in
#                   equivalence/mplus-ug/tight-known/.
#   known-growth-*, known-lta-*
#                   case 19 of equivalence/mplus-fixtures
#                   (cases/19-known-class-growth-lta.R), its returned/ outputs:
#                   ML, observed information, STARTS = 200 50.
#
#   fit         model, log likelihood, free parameters, AIC, BIC, as printed
#   parameters  model, Mplus's section (latent_class: "1.2" is known class 1
#               and class 2, "CG#1" a block of the known class,
#               "Categorical.Latent.Variables"), header, parameter, the
#               estimate and standard error as printed.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-known-class-mplus.R

ug <- file.path("equivalence", "mplus-ug")
fixtures <- file.path("equivalence", "mplus-fixtures")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-ug is restored" = dir.exists(file.path(ug, "tight-known")),
          "equivalence/mplus-fixtures/returned is restored" = dir.exists(file.path(fixtures, "returned")))
data_dir <- file.path("tests", "equivalence", "data")

sources <- data.frame(
  model = c("ex8.8", "ex8.13", "known-growth-lcgameas", "known-growth-gmmvar", "known-lta-ltabin",
            "known-lta-continuous-ltacont", "known-growth-demo-lcgameas", "known-lta-demo-ltademo"),
  output = c(file.path(ug, "tight-known", "ex8.8-tight.out"),
             file.path(ug, "tight-known", "ex8.13part2-tight-ml.out"),
             file.path(fixtures, "returned", c("known-growth-lcgameas.out", "known-growth-gmmvar.out",
                                               "known-lta-ltabin.out", "known-lta-continuous-ltacont.out",
                                               "known-growth-demo-lcgameas.out",
                                               "known-lta-demo-ltademo.out"))),
  data = c(file.path(ug, "listings", c("ex8.8.dat", "ex8.13.dat")),
           file.path(fixtures, "kit", c("known-growth.dat", "known-growth.dat", "known-lta.dat",
                                        "known-lta-continuous.dat", "known-growth-demo.dat",
                                        "known-lta-demo.dat"))),
  target = c("known-class-ex8.8.dat", "known-class-ex8.13.dat", "known-class-growth.dat",
             "known-class-growth.dat", "known-class-lta.dat", "known-class-lta-continuous.dat",
             "known-class-growth-demo.dat", "known-class-lta-demo.dat"))
stopifnot("every Mplus output is present" = all(file.exists(sources$output)))

read_output <- function(path) {
  # MplusAutomation cannot read the class counts of a KNOWNCLASS output (it
  # warns and leaves them out); the summaries and parameters are complete.
  withCallingHandlers(MplusAutomation::readModels(path, quiet = TRUE),
                      warning = function(w) {
                        if (grepl("coercion", conditionMessage(w))) invokeRestart("muffleWarning")
                      },
                      message = function(m) invokeRestart("muffleMessage"))
}
outputs <- lapply(sources$output, read_output)

fit <- do.call(rbind, lapply(seq_len(nrow(sources)), \(i) {
  s <- outputs[[i]]$summaries
  data.frame(model = sources$model[[i]], log_likelihood = s$LL, n_parameters = s$Parameters,
             aic = s$AIC, bic = s$BIC)
}))
parameters <- do.call(rbind, lapply(seq_len(nrow(sources)), \(i) {
  p <- outputs[[i]]$parameters$unstandardized
  data.frame(model = sources$model[[i]], latent_class = p$LatentClass, header = p$paramHeader,
             parameter = p$param, estimate = p$est, se = p$se)
}))
version <- unique(vapply(sources$output, \(path) {
  sub("^Mplus VERSION ([0-9.]+).*$", "\\1", grep("^Mplus VERSION", readLines(path, warn = FALSE),
                                                  value = TRUE)[[1L]])
}, character(1)))
stopifnot("one Mplus version" = length(version) == 1L)

copies <- unique(sources[c("data", "target")])
data <- lapply(seq_len(nrow(copies)), \(i) {
  target <- file.path(data_dir, copies$target[[i]])
  stopifnot(file.copy(copies$data[[i]], target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})
content <- list(
  fit = fit, parameters = parameters,
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-known-class-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data,
    source = paste("Mplus 9.1.1 (full): User's Guide ex8.8 and ex8.13 part 2 rerun at tight",
                   "convergence (equivalence/mplus-ug/tight-known/), and case 19 of",
                   "equivalence/mplus-fixtures (returned/known-*.out), ESTIMATOR = ML,",
                   "INFORMATION = OBSERVED, STARTS = 200 50, PROCESSORS = 1")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "known-class-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
