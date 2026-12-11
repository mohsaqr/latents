# Writes fixtures/indicator-families-mplus.json, the stored reference of the
# Mplus comparisons in test-indicator-families.R, from
#
# - the Mplus 9.1.1 Demo runs of case 17 of equivalence/mplus-fixtures
#   (cases/17-indicator-families.R; outputs in its returned/): ten models of
#   censored, count, zero-inflated and cumulative ordinal indicators;
# - the Mplus 9.1.1 run of User's Guide example 7.11 (binary, censored,
#   nominal and zero-inflated Poisson indicators, MLR) in
#   equivalence/mplus-ug-fixtures/listings/ex7.11.out;
#
# and copies their data to tests/equivalence/data/indicator-families.dat and
# data/ex7.11.dat.
#
#   fit         model, log likelihood, free parameters, AIC, BIC, aBIC
#   parameters  model, Mplus class, header, parameter, estimate and standard
#               error as printed (class-specific rows; [c#k] with class NA)
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-indicator-families-mplus.R

root <- file.path("equivalence", "mplus-fixtures")
listing <- file.path("equivalence", "mplus-ug-fixtures", "listings", "ex7.11")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-fixtures is restored" = dir.exists(root),
          "the ex7.11 listing is restored" = file.exists(paste0(listing, ".out")))
source(file.path(root, "helpers.R"))
models <- c("censvar", "censeq", "zip", "zip2", "zinb", "poisson", "nbequal", "cumlogit",
            "cumprobit", "mixed")
files <- c(stats::setNames(file.path(root, "returned",
                                     sprintf("indicator-families-%s.out", models)), models),
           ex7.11 = paste0(listing, ".out"))
outputs <- lapply(files, read_mplus)

fit <- do.call(rbind, lapply(names(outputs), \(model) {
  s <- outputs[[model]]$summaries
  data.frame(model = model, log_likelihood = s$LL, n_parameters = s$Parameters,
             aic = s$AIC, bic = s$BIC, abic = s$aBIC)
}))
parameters <- do.call(rbind, lapply(names(outputs), \(model) {
  p <- outputs[[model]]$parameters$unstandardized
  class_rows <- p$LatentClass %in% as.character(1:9) & p$se > 0
  logits <- p$paramHeader == "Means" & grepl("^C#", p$param)
  rows <- p[class_rows | logits, ]
  data.frame(model = model,
             mplus_class = ifelse(grepl("^C#", rows$param) & rows$paramHeader == "Means", NA_integer_,
                                  suppressWarnings(as.integer(rows$LatentClass))),
             header = rows$paramHeader, parameter = rows$param, estimate = rows$est, se = rows$se)
}))
version <- unique(vapply(outputs, \(output) sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
  grep("^Mplus VERSION", output$output, value = TRUE)[[1L]]), character(1)))
stopifnot("one Mplus version" = length(version) == 1L)

targets <- file.path("tests", "equivalence", "data", c("indicator-families.dat", "ex7.11.dat"))
stopifnot(file.copy(c(file.path(root, "kit", "indicator-families.dat"), paste0(listing, ".dat")),
                    targets, overwrite = TRUE))
content <- list(
  fit = fit, parameters = parameters,
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-indicator-families-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(targets, \(target) list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("equivalence/mplus-fixtures case 17 (indicator-families), Mplus 9.1.1 Demo,",
                   "ESTIMATOR = ML, INFORMATION = OBSERVED, STARTS = 200 50, PROCESSORS = 1:",
                   "returned/indicator-families-<model>.out; User's Guide ex7.11 rerun with",
                   "Mplus 9.1.1, equivalence/mplus-ug-fixtures/listings/ex7.11.out (MLR)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "indicator-families-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
