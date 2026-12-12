# Writes fixtures/fmm-structural-mplus.json, the stored reference of
# test-fmm-structural.R, from the Mplus 9.1.1 runs of the m5-structural-fmm
# kit (equivalence/m5-structural-fmm/mplus/: inputs, outputs and saved data),
# and copies their data to tests/equivalence/data/.
#
#   m0     mixture CFA (one factor, six indicators, two classes), no covariate
#   m1     m0 with c ON x1 x2
#   m2     m0 with f ON x1 x2, y3 ON x2 and c ON x1
#   m3     m2 with f ON x1 and y3 ON x2 free in each class
#   m2miss m2 on the data with 12% of the indicator values missing (FIML)
#   m4     three classes: f ON x2 and c ON x1
#   ex720  Mplus User's Guide example 7.20 (SEM mixture, f2 ON f1 by class)
#
# Per model: `fit` (log likelihood, free parameters, AIC, BIC, entropy, as
# printed), `parameters` (every printed row of MODEL RESULTS and of the
# StdYX, StdY and Std sections: section, Mplus class, header, name, estimate
# and MLR error), `r_squared` (class, variable, estimate, error) and `scores`
# (the first 200 saved rows at ten decimals: the factor scores F and C_F and
# the class probabilities).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-structural-mplus.R

kit <- file.path("equivalence", "m5-structural-fmm")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit is restored" = dir.exists(file.path(kit, "mplus")),
          "MplusAutomation reads the outputs" = requireNamespace("MplusAutomation", quietly = TRUE))
models <- c("m0", "m1", "m2", "m3", "m2miss", "m4", "ex720")
sections <- c(unstandardized = "unstandardized", stdyx = "stdyx.standardized",
              stdy = "stdy.standardized", std = "std.standardized")

read_model <- function(model) {
  # MplusAutomation 1.1.1 cannot read the class counts of a 9.1.1 output (it
  # compares the version "9.1.1" as a number); they are not used here, and
  # its message and warning about them are not passed on.
  parsed <- withCallingHandlers(
    MplusAutomation::readModels(file.path(kit, "mplus", paste0(model, ".out")), quiet = TRUE),
    warning = function(condition) {
      if (grepl("NAs introduced by coercion", conditionMessage(condition), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    })
  parameters <- do.call(rbind, lapply(names(sections), function(section) {
    table <- parsed$parameters[[sections[[section]]]]
    data.frame(section = section, class = table$LatentClass, header = table$paramHeader,
               name = table$param, estimate = table$est, se = table$se,
               stringsAsFactors = FALSE)
  }))
  # MplusAutomation reads a section whose only name is the factor F as the
  # logical FALSE.
  parameters$name[parameters$name == "FALSE"] <- "F"
  # A fixed row prints an error of zero (or 999 for its ratio); kept, flagged.
  parameters$fixed <- parameters$se == 0 | parameters$se == 999
  saved <- utils::read.table(file.path(kit, "mplus", paste0(model, "-saved.dat")),
                             col.names = names(parsed$savedata), na.strings = "*")
  list(model = model,
       mplus_version = parsed$summaries$Mplus.version,
       fit = with(parsed$summaries, list(log_likelihood = LL, n_parameters = Parameters,
                                         aic = AIC, bic = BIC, entropy = Entropy)),
       class_proportions = unname(colMeans(saved[grep("^CPROB", names(saved))])),
       parameters = parameters,
       r_squared = with(parsed$parameters$r2, data.frame(
         class = LatentClass, variable = ifelse(param == "FALSE", "F", param),
         estimate = est, se = se,
         stringsAsFactors = FALSE)),
       scores = saved[seq_len(200L), setdiff(names(saved), c(paste0("Y", 1:6), "X1", "X2")),
                      drop = FALSE])
}

data_files <- c(mimic = "mimic.csv", mimic_missing = "mimic-missing.csv", three = "three.csv",
                ex720 = "ex7.20.csv")
copied <- lapply(data_files, function(file) {
  target <- file.path("tests", "equivalence", "data", paste0("fmm-structural-", file))
  stopifnot(file.copy(file.path(kit, "data", file), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})
fixture <- list(
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-fmm-structural-mplus.R",
    generated_at = "2026-12-12",
    data = paste(
      "mimic, mimic-missing, three: simulated by equivalence/m5-structural-fmm/make-data.R",
      "(seeds 20261212, 20261213, 20261214);",
      "ex7.20: the data of Mplus User's Guide example 7.20 (statmodel.com)."),
    inputs = "equivalence/m5-structural-fmm/mplus/{m0,m1,m2,m3,m2miss,m4,ex720}.inp",
    data_files = copied),
  models = stats::setNames(lapply(models, read_model), models))
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "fmm-structural-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
