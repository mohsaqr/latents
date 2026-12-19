# Writes fixtures/survival-published-mplus-ug.json, the published reference of
# test-survival-likelihood.R: the outputs of two survival examples of the
# Mplus User's Guide as posted by Muthen & Muthen (Mplus 8.8, 2022), and
# copies the examples' data, as shipped with Mplus, to tests/equivalence/data.
#
#   ex6.19  discrete-time survival analysis: four period indicators u1-u4
#           (999 after the event or the censoring) and x with one proportional
#           effect on the hazard logits (f BY u1-u4@1; f ON x; f@0), MLR
#   ex6.20  continuous-time survival analysis, the Cox regression of t on x
#           (tc = 1 a right-censored time), MLR
#
# Every number is as the posted output prints it (three decimals).
# `parameters` has one row per printed estimate with a standard error:
# example, section, name, estimate, se.
#
# Run from the package root (it downloads the two posted outputs):
#   Rscript tests/equivalence/fixtures/make-survival-published.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
shipped <- "/Applications/Mplus/Examples/usersguide"
stopifnot("the User's Guide examples shipped with Mplus are installed" = dir.exists(shipped))
examples <- c("ex6.19", "ex6.20")
address <- function(example) sprintf("https://www.statmodel.com/usersguide/chap6/%s.html", example)

posted <- lapply(stats::setNames(nm = examples), \(example) {
  page <- tempfile(fileext = ".html")
  status <- utils::download.file(address(example), page, quiet = TRUE,
                                 headers = c("User-Agent" = "Mozilla/5.0"))
  stopifnot("the posted output was downloaded" = status == 0L)
  lines <- gsub("<[^>]*>", "", readLines(page, warn = FALSE))
  list(sha256 = unname(tools::sha256sum(page)), lines = lines[nzchar(trimws(lines))])
})

read_fit <- function(example) {
  lines <- posted[[example]]$lines
  value <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  stopifnot("the posted run ended normally" =
              any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  data.frame(example = example, n = value("Number of observations"),
             log_likelihood = value("H0 Value"),
             scaling_correction = value("H0 Scaling Correction Factor"),
             n_parameters = value("Number of Free Parameters"), bic = value("Bayesian \\(BIC\\)"),
             version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                           grep("^Mplus VERSION", lines, value = TRUE)[[1L]]))
}
read_results <- function(example) {
  lines <- posted[[example]]$lines
  body <- lines[seq(grep("^MODEL RESULTS", lines)[[1L]] + 1L,
                    grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]] - 1L)]
  numeric_row <- grepl("^\\s+\\S+\\s+-?[0-9.]+\\s+[0-9.]+\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", body)
  header_row <- !numeric_row & !grepl("Two-Tailed|Estimate", body)
  section <- c(NA_character_, trimws(body[header_row]))[cumsum(header_row) + 1L]
  fields <- strsplit(trimws(body[numeric_row]), "\\s+")
  rows <- data.frame(example = example, section = gsub("\\s+", " ", section[numeric_row]),
                     name = vapply(fields, `[[`, character(1), 1L),
                     estimate = as.numeric(vapply(fields, `[[`, character(1), 2L)),
                     se = as.numeric(vapply(fields, `[[`, character(1), 3L)))
  # Fixed loadings and the factor's zero variance are not estimates.
  rows[rows$se > 0, , drop = FALSE]
}
fit <- do.call(rbind, lapply(examples, read_fit))
parameters <- do.call(rbind, lapply(examples, read_results))
rownames(parameters) <- NULL
stopifnot("one Mplus version" = length(unique(fit$version)) == 1L)

targets <- file.path("tests", "equivalence", "data", sprintf("survival-%s.dat", examples))
stopifnot(all(file.copy(file.path(shipped, paste0(examples, ".dat")), targets, overwrite = TRUE)))

content <- list(
  fit = fit[c("example", "n", "log_likelihood", "scaling_correction", "n_parameters", "bic")],
  parameters = parameters,
  posted = lapply(examples, \(example) {
    list(example = example, url = address(example), sha256 = posted[[example]]$sha256)
  }),
  provenance = list(
    program = "Mplus", version = fit$version[[1L]],
    generated_by = "tests/equivalence/fixtures/make-survival-published.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(targets, \(target) list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("Mplus User's Guide examples 6.19 and 6.20: the outputs posted at",
                   "statmodel.com/usersguide/chap6 (Mplus 8.8, 04/19/2022), read from the",
                   "pages named in `posted`; data as shipped with Mplus 9.1.1")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "survival-published-mplus-ug.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
