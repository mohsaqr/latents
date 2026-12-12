# Writes fixtures/survival-mixture-mplus.json, the Mplus 9.1.1 (Demo)
# reference of test-survival-mixture.R, from the outputs of the kit
# equivalence/survival-mixtures/mplus (inputs *.inp, data *.dat, outputs
# *.out; run-all.sh runs them), and copies the kit's data to
# tests/equivalence/data/survival-*.csv.
#
#   cox1, cox1tied        Cox regression of one class (MLR), untied and tied times
#   cox2, cox2ml          two-class Cox mixture (class-specific slopes, a class
#                         intercept, c ON z), MLR and ML standard errors
#   cox2tied              the same on tied times (ML)
#   exponential2          two-class mixture with a parametric baseline hazard
#                         constant over one interval (BASEHAZARD = ON): the
#                         exponential mixture, in the log-hazard metric
#   discrete2             discrete-time survival mixture of five period
#                         indicators (the model of User's Guide example 8.16)
#   ex7.30                the posted output of User's Guide example 7.30 (a
#                         Cox regression with known classes), typed from
#                         equivalence/mplus-ug-fixtures/listings/ex7.30.out
#
# Every number is as Mplus prints it (three decimals). `parameters` has one
# row per printed estimate: run, block ("Latent Class 1", "Categorical Latent
# Variables", ...), section ("T ON", "Intercepts", "Thresholds", "C#1 ON",
# "Base Hazard Parameters"), name, estimate, se.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-survival-mixture-mplus.R

kit <- file.path("equivalence", "survival-mixtures")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/survival-mixtures is restored" = dir.exists(kit))

read_results <- function(run) {
  lines <- readLines(file.path(kit, "mplus", paste0(run, ".out")))
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]]
  body <- lines[seq(from + 1L, to - 1L)]
  body <- body[nzchar(trimws(body))]
  numeric_row <- grepl("^\\s+\\S+\\s+-?[0-9.]+\\s+[0-9.]+\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", body)
  block_row <- grepl("^(Latent Class|Categorical Latent)", body)
  hazard_part <- cumsum(grepl("^Base Hazard Parameters", body)) > 0L
  header_row <- !numeric_row & !block_row &
    !grepl("Two-Tailed|Estimate|^Base Hazard Parameters", body)
  # Each estimate belongs to the last block and section heading above it.
  last <- function(is_heading) {
    index <- cumsum(is_heading)
    c(NA_character_, trimws(body[is_heading]))[index + 1L]
  }
  block <- last(block_row)
  section <- last(header_row | block_row)
  # The baseline hazards are listed by class under their own heading.
  section[hazard_part] <- "Base Hazard Parameters"
  fields <- strsplit(trimws(body[numeric_row]), "\\s+")
  data.frame(run = run, block = block[numeric_row],
             section = gsub("\\s+", " ", section[numeric_row]),
             name = vapply(fields, `[[`, character(1), 1L),
             estimate = as.numeric(vapply(fields, `[[`, character(1), 2L)),
             se = as.numeric(vapply(fields, `[[`, character(1), 3L)),
             stringsAsFactors = FALSE)
}
read_fit <- function(run) {
  lines <- readLines(file.path(kit, "mplus", paste0(run, ".out")))
  value <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  data.frame(run = run, log_likelihood = value("H0 Value"),
             n_parameters = value("Number of Free Parameters"),
             bic = value("Bayesian \\(BIC\\)"),
             version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                           grep("^Mplus VERSION", lines, value = TRUE)[[1L]]),
             stringsAsFactors = FALSE)
}
runs <- c("cox1", "cox1tied", "cox2", "cox2ml", "cox2tied", "exponential2", "discrete2")
fit <- do.call(rbind, lapply(runs, read_fit))
stopifnot("one Mplus version" = length(unique(fit$version)) == 1L)
parameters <- do.call(rbind, lapply(runs, read_results))

copies <- c("aft_exponential.csv" = "survival-aft-exponential.csv",
            "aft_weibull.csv" = "survival-aft-weibull.csv",
            "aft_lognormal.csv" = "survival-aft-lognormal.csv",
            "aft_loglogistic.csv" = "survival-aft-loglogistic.csv",
            "aft_weibull_tied.csv" = "survival-aft-weibull-tied.csv",
            "discrete.csv" = "survival-discrete.csv",
            "discrete_separated.csv" = "survival-discrete-separated.csv")
targets <- file.path("tests", "equivalence", "data", unname(copies))
stopifnot(all(file.copy(file.path(kit, "data", names(copies)), targets, overwrite = TRUE)))

content <- list(
  fit = fit[c("run", "log_likelihood", "n_parameters", "bic")],
  parameters = parameters,
  # User's Guide example 7.30, as posted by statmodel.com (Mplus 8): the Cox
  # regression of t on x with the two classes known from u.
  ex7.30 = list(log_likelihood = -98.989, n_parameters = 3L,
                x = list(estimate = 0.541, se = 0.057),
                class_2_intercept = list(estimate = 0.974, se = 0.117),
                class_1_logit = list(estimate = -0.160, se = 0.090)),
  provenance = list(
    program = "Mplus", version = fit$version[[1L]],
    generated_by = "tests/equivalence/fixtures/make-survival-mixture-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(c(targets[c(1L, 2L, 5L, 6L)],
                    "tests/equivalence/data/survival-ex7.30.dat"),
                  \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Mplus Demo 9.1.1, kit equivalence/survival-mixtures/mplus (*.inp,",
                   "*.out); ex7.30 from the output posted with the Mplus User's Guide")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "survival-mixture-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
