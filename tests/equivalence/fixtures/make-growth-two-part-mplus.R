# Writes fixtures/growth-two-part-mplus.json, the stored Mplus reference of
# test-growth-two-part.R, from Mplus 9.1.1 Demo runs of two-part growth
# mixtures (DATA TWOPART, TYPE = MIXTURE, ALGORITHM = INTEGRATION, MLR) on
# simulated data, and copies the data to tests/equivalence/data/.
#
#   fit         run, data, log likelihood (of the binary indicators and the
#               logs of the positive amounts), free parameters, BIC, as printed
#   parameters  run, latents' key, Mplus's estimate and standard error as printed
#
# The runs, in the kit equivalence/growth-two-part/mplus/ (inputs beside them;
# the data are written by equivalence/growth-two-part/simulate-data.R):
#   tp2a        tp2.dat: two classes, three occasions, a random intercept in
#               each part (correlated), occasion residual variances; Mplus's
#               own starts (STARTS = 40 10)
#   tp2a-start  the same model started at latents' estimates (STARTS = 0)
#   tp3b        tp3.dat: also a random slope of the continuous part (three
#               random effects), one residual variance; Mplus's own starts
# Mplus's class c is latents' class c in tp2a-start and tp3b (read from the
# continuous intercepts of each output); tp2a is another maximum, compared
# through latents' likelihood at its estimates.
# Mplus's binary part has one threshold and the mean of iu in class 1 (zero in
# class 2): latents' binary intercept is -threshold in class 2 and
# iu - threshold in class 1.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-growth-two-part-mplus.R

kit <- file.path("equivalence", "growth-two-part")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/growth-two-part is restored" = dir.exists(kit))

runs <- data.frame(run = c("tp2a", "tp2a-start", "tp3b"), data = c("tp2.dat", "tp2.dat", "tp3.dat"),
                   # one residual variance for every occasion (held equal in the input)
                   equal_variance = c(FALSE, FALSE, TRUE))

key_of <- function(header, name, class, equal_variance) {
  name <- toupper(name)
  growth <- c(SU = "binary|time", IY = "continuous|(Intercept)", SY = "continuous|time")
  if (header == "Means" && name %in% names(growth)) {
    return(sprintf("coefficients|class_%s|%s", class, growth[[name]]))
  }
  if (header == "Means" && name == "IU") return("binary_intercept_difference")
  if (header == "Thresholds" && name == "BIN1$1") return("threshold")
  if (header == "Means" && name == "C#1") return("class_logit")
  variance <- c(IU = "binary|(Intercept)", IY = "continuous|(Intercept)", SY = "continuous|time")
  if (header == "Variances" && name %in% names(variance)) {
    return(sprintf("random|%s|Variance", variance[[name]]))
  }
  if (header == "IU.WITH" && name == "IY") {
    return("random|binary ~ continuous|(Intercept) ~ (Intercept)|Covariance")
  }
  if (header == "IU.WITH" && name == "SY") {
    return("random|binary ~ continuous|(Intercept) ~ time|Covariance")
  }
  if (header == "IY.WITH" && name == "SY") return("random|continuous|(Intercept) ~ time|Covariance")
  if (header == "Residual.Variances" && grepl("^CONT[0-9]$", name)) {
    if (equal_variance) return("residual_variance|equal")
    return(sprintf("residual_variance|%d", as.integer(sub("CONT", "", name)) - 1L))
  }
  NA_character_
}

rows <- lapply(seq_len(nrow(runs)), function(i) {
  # readModels() warns about the ragged table of category proportions, which
  # is not read here.
  output <- withCallingHandlers(
    MplusAutomation::readModels(file.path(kit, "mplus", paste0(runs$run[[i]], ".out")),
                                what = c("summaries", "parameters"), quiet = TRUE),
    warning = function(condition) {
      if (grepl("number of columns of result", conditionMessage(condition), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    })
  p <- output$parameters$unstandardized
  # A fixed parameter prints a standard error of 0 (the slope of the binary
  # part, the factor means of the reference class).
  p <- p[p$se > 0, ]
  keys <- vapply(seq_len(nrow(p)), function(j) {
    key_of(p$paramHeader[[j]], p$param[[j]], p$LatentClass[[j]], runs$equal_variance[[i]])
  }, character(1))
  kept <- data.frame(run = runs$run[[i]], key = keys, estimate = p$est, se = p$se)
  # Parameters held equal across the classes are printed once per class.
  kept <- kept[!is.na(kept$key) & !duplicated(kept$key), ]
  summaries <- output$summaries
  stopifnot("every free parameter has a key" = nrow(kept) == summaries$Parameters)
  list(fit = data.frame(run = runs$run[[i]], data = runs$data[[i]], log_likelihood = summaries$LL,
                        n_parameters = summaries$Parameters, bic = summaries$BIC),
       parameters = kept)
})
fit <- do.call(rbind, lapply(rows, `[[`, "fit"))
parameters <- do.call(rbind, lapply(rows, `[[`, "parameters"))

# tp1.dat (one class, four occasions) is the data of the GLMMadaptive comparison.
data_files <- c(unique(runs$data), "tp1.dat")
targets <- file.path("tests", "equivalence", "data", paste0("growth-two-part-", data_files))
stopifnot(all(file.copy(file.path(kit, "data", data_files), targets, overwrite = TRUE)))
content <- list(
  fit = fit, parameters = parameters,
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-growth-two-part-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(targets, \(target) list(path = target,
                                          sha256 = unname(tools::sha256sum(target)))),
    source = paste("Mplus 9.1.1 Demo runs of the kit equivalence/growth-two-part/mplus",
                   "(DATA TWOPART, TYPE = MIXTURE, ALGORITHM = INTEGRATION, estimator MLR)",
                   "on data simulated by equivalence/growth-two-part/simulate-data.R")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-two-part-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
