# Writes fixtures/growth-distal-mplus.json (and, when the Latent GOLD listings
# of the kit are present, fixtures/growth-distal-latentgold.json), the stored
# references of test-growth-distal.R, from the kit equivalence/growth-distal
# (Mplus 9.1.1 Demo outputs in mplus/, Latent GOLD 6.1 listings in
# latentgold/returned/), and copies the kit's simulated data to
# tests/equivalence/data/. The data of User's Guide example 8.6 are already
# there (multivariate-outcomes-ex8.6.dat).
#
# Mplus: per model the log likelihood and free-parameter count as printed;
#        every free parameter of MODEL RESULTS (header, parameter, class,
#        estimate and standard error, three decimals); RESULTS IN PROBABILITY
#        SCALE (class, category, estimate, standard error); LATENT CLASS
#        INDICATOR ODDS RATIOS (class 1 compared with class 2: the kind of odds,
#        category, estimate, standard error and limits); and the chi-square
#        test of EQUALITY TESTS OF INTERCEPTS/PROBABILITIES of the distal
#        outcome, where Mplus prints one.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-growth-distal.R

kit <- file.path("equivalence", "growth-distal")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/growth-distal is restored" = dir.exists(kit))

target <- file.path("tests", "equivalence", "data", "growth-distal-distal3-long.csv")
stopifnot(file.copy(file.path(kit, "data", "distal3-long.csv"), target, overwrite = TRUE))
ug_data <- file.path("tests", "equivalence", "data", "multivariate-outcomes-ex8.6.dat")
stopifnot("the posted data of example 8.6 are those of the kit" =
            identical(unname(tools::md5sum(ug_data)),
                      unname(tools::md5sum(file.path(kit, "data", "ex8.6.dat")))))
data_record <- function(paths) {
  lapply(paths, \(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}

models <- c("ex8.6-mlr", "ex8.6-ml", "distal3-ordinal", "distal3-nominal",
            "distal3-binary-byclass")
distal <- c("ex8.6-mlr" = "U", "ex8.6-ml" = "U", "distal3-ordinal" = "U3",
            "distal3-nominal" = "U3", "distal3-binary-byclass" = "UB")
read_lines <- function(model) {
  readLines(file.path(kit, "mplus", paste0(model, ".out")), warn = FALSE)
}
section <- function(lines, from, to) {
  start <- grep(from, lines)[[1L]]
  ends <- grep(to, lines)
  lines[seq.int(start, min(ends[ends > start]) - 1L)]
}
numbers <- function(line) {
  as.numeric(regmatches(line, gregexpr("-?[0-9]+[.][0-9]+", line))[[1L]])
}

fit <- do.call(rbind, lapply(models, \(model) {
  lines <- read_lines(model)
  data.frame(model = model,
             log_likelihood = numbers(grep("H0 Value", lines, value = TRUE)[[1L]]),
             n_parameters = as.integer(sub(".* ", "", grep("Number of Free Parameters", lines,
                                                           value = TRUE)[[1L]])))
}))
parameters <- do.call(rbind, lapply(models, \(model) {
  rows <- MplusAutomation::readModels(file.path(kit, "mplus", paste0(model, ".out")),
                                      quiet = TRUE)$parameters$unstandardized
  # A fixed parameter is printed with a standard error of zero.
  rows <- subset(rows, se > 0)
  data.frame(model = model, header = rows$paramHeader, parameter = rows$param,
             class = rows$LatentClass, estimate = rows$est, se = rows$se)
}))
probabilities <- do.call(rbind, lapply(models, \(model) {
  block <- section(read_lines(model), "^RESULTS IN PROBABILITY SCALE", "^EQUALITY TESTS OF")
  class <- cumsum(grepl("^Latent Class [0-9]+", block))
  rows <- grep("^ +Category [0-9]+ ", block)
  values <- t(vapply(block[rows], numbers, numeric(4), USE.NAMES = FALSE))
  data.frame(model = model, class = class[rows],
             category = as.integer(sub("^ +Category ([0-9]+) .*$", "\\1", block[rows])),
             estimate = values[, 1L], se = values[, 2L])
}))
odds_ratios <- do.call(rbind, lapply(models, \(model) {
  block <- section(read_lines(model), "^LATENT CLASS INDICATOR ODDS RATIOS",
                   "^LOGISTIC REGRESSION ODDS RATIO")
  stopifnot("the odds ratios compare class 1 with class 2" =
              any(grepl("Latent Class 1 Compared to Latent Class 2", block)))
  rows <- grep("^ +Category [>=] [0-9]+ ", block)
  values <- t(vapply(block[rows], numbers, numeric(4), USE.NAMES = FALSE))
  data.frame(model = model,
             odds = ifelse(grepl("Category >", block[rows]), "above the category",
                           "the category"),
             category = as.integer(sub("^ +Category [>=] ([0-9]+) .*$", "\\1", block[rows])),
             estimate = values[, 1L], se = values[, 2L], lower = values[, 3L],
             upper = values[, 4L])
}))
tests <- do.call(rbind, lapply(models, \(model) {
  block <- section(read_lines(model), "^EQUALITY TESTS OF", "^LATENT CLASS INDICATOR ODDS")
  at <- grep(sprintf("^%s$", distal[[model]]), trimws(block))
  # Mplus prints no such test for a nominal outcome.
  if (length(at) == 0L) return(NULL)
  line <- block[[at[[1L]] + 1L]]
  data.frame(model = model, statistic = numbers(line)[[1L]],
             df = as.integer(sub(".* ", "", trimws(line))))
}))
version <- unique(vapply(models, \(model) {
  sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
      grep("^Mplus VERSION", read_lines(model), value = TRUE)[[1L]])
}, character(1)))
stopifnot("one Mplus version" = length(version) == 1L)
jsonlite::write_json(list(
  fit = fit, parameters = parameters, probabilities = probabilities,
  odds_ratios = odds_ratios, tests = tests,
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-growth-distal.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(c(ug_data, target)),
    source = paste(
      "equivalence/growth-distal/mplus, Mplus 9.1.1 Demo, STARTS = 100 20,",
      "PROCESSORS = 1, tight convergence criteria: ex8.6-mlr.out (User's Guide",
      "example 8.6 as posted, MLR) and ex8.6-ml.out (ML, observed information) on",
      "the posted data; distal3-ordinal.out and distal3-nominal.out (ML, observed",
      "information) and distal3-binary-byclass.out (MLR; residual variances and",
      "growth-factor covariances class-specific) on the kit's simulated data"))),
  file.path("tests", "equivalence", "fixtures", "growth-distal-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")

# Latent GOLD 6.1: per model the log likelihood and parameter count, and the
# class-specific probabilities of the distal outcome from the Profile listing.
listings <- file.path(kit, "latentgold", "returned")
latentgold_models <- sub("[.]lst$", "", list.files(listings, pattern = "[.]lst$"))
if (length(latentgold_models) > 0L) {
  read_listing <- function(model) {
    lines <- iconv(readLines(file.path(listings, paste0(model, ".lst")), warn = FALSE,
                             encoding = "latin1"), "latin1", "UTF-8")
    value <- function(label) {
      line <- grep(paste0("^", label, "\t"), lines, value = TRUE)[[1L]]
      as.numeric(strsplit(line, "\t")[[1L]][[2L]])
    }
    from <- grep("^Regression Parameters", lines)[[1L]]
    to <- grep("^Paired Comparisons", lines)[[1L]]
    block <- lines[seq.int(from, to - 1L)]
    part <- cumsum(block %in% c("Regression Parameters\t", "Variances\t",
                                "Covariances / Associations\t"))
    names <- c("regression", "variance", "covariance")
    rows <- lapply(seq_along(block), \(index) {
      fields <- strsplit(block[[index]], "\t")[[1L]]
      if (length(fields) < 7L) return(NULL)
      if (!all(grepl("^-?[0-9]+[.]?[0-9]*(e-?[0-9]+)?$", fields[6:7]))) return(NULL)
      data.frame(model = model, section = names[[part[[index]]]],
                 term = trimws(gsub(" +", " ", paste(fields[1:5], collapse = " "))),
                 estimate = as.numeric(fields[[6L]]), se = as.numeric(fields[[7L]]))
    })
    list(fit = data.frame(model = model, log_likelihood = value("Log-likelihood \\(LL\\)"),
                          n_parameters = value("Number of parameters \\(Npar\\)")),
         parameters = do.call(rbind, rows))
  }
  read <- lapply(latentgold_models, read_listing)
  jsonlite::write_json(list(
    fit = do.call(rbind, lapply(read, `[[`, "fit")),
    parameters = do.call(rbind, lapply(read, `[[`, "parameters")),
    provenance = list(
      program = "Latent GOLD", version = "6.1",
      generated_by = "tests/equivalence/fixtures/make-growth-distal.R",
      generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      data = data_record(c(ug_data, target)),
      source = paste(
        "equivalence/growth-distal/latentgold, Latent GOLD 6.1 syntax under Wine,",
        "bayes constants 0, tolerance 1e-12, the two growth factors integrated by",
        "Gauss-Hermite quadrature with the number of nodes in each file's name:",
        paste(paste0(latentgold_models, ".lst"), collapse = ", "), "in returned/"))),
    file.path("tests", "equivalence", "fixtures", "growth-distal-latentgold.json"),
    auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
