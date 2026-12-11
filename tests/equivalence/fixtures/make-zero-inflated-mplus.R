# Writes fixtures/zero-inflated-mplus-ug.json, the stored reference of the
# Mplus comparisons in test-zero-inflated-regression.R, from the Mplus 9.1.1
# runs of User's Guide examples 7.2 (zero-inflated Poisson mixture regression)
# and 8.11 (zero-inflated Poisson LCGA) kept in
# equivalence/mplus-ug-fixtures/listings/ (the accepted runs of that kit, its
# README.md), and copies their data to tests/equivalence/data/.
#
#   fit         example, log likelihood, free parameters, AIC, BIC, as printed
#   parameters  example, Mplus class (NA for the categorical latent variable),
#               the printed row (header, name), estimate and MLR error as
#               printed, and the latents coefficient it is: `class_{k}` in a
#               name stands for the latents class paired with Mplus's class k
#               (the test pairs them), and `flip` marks the class logit,
#               whose sign depends on that pairing (Mplus's C#1 is its class 1
#               against class 2; latents' membership.class_2 the reverse).
#
# Only free parameters are kept: ex8.11's growth loadings, its count
# intercepts and the mean of II are fixed in the input.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-zero-inflated-mplus.R

listings <- file.path("equivalence", "mplus-ug-fixtures", "listings")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-ug-fixtures is restored" = dir.exists(listings))
source(file.path("equivalence", "mplus-ug", "compare-functions.R"))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")

copy_data <- function(example) {
  target <- file.path(data_dir, sprintf("zero-inflated-%s.dat", example))
  stopifnot(file.copy(file.path(listings, sprintf("%s.dat", example)), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
}

output_lines <- function(example) readLines(file.path(listings, sprintf("%s.out", example)), warn = FALSE)

printed_value <- function(lines, pattern) {
  line <- grep(pattern, lines, value = TRUE)[[1L]]
  as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", line))
}

fit_row <- function(example) {
  lines <- output_lines(example)
  data.frame(example = example,
             log_likelihood = printed_value(lines, "^\\s+H0 Value"),
             n_parameters = printed_value(lines, "^Number of Free Parameters"),
             aic = printed_value(lines, "^\\s+Akaike \\(AIC\\)"),
             bic = printed_value(lines, "^\\s+Bayesian \\(BIC\\)"))
}

mplus_version <- function(example) {
  sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
      grep("^Mplus VERSION", output_lines(example), value = TRUE)[[1L]])
}

# The latents coefficient of each printed row (NA: a fixed row, left out).
parameter_ex7_2 <- function(header, name) {
  name <- tolower(name)
  switch(header,
    "U ON" = if (name == "x1") "coefficient.common.x1" else "coefficient.class_{k}.x2",
    "U#1 ON" = sprintf("logit_inflation.common.%s", name),
    "C#1 ON" = sprintf("membership.class_2.%s", name),
    Intercepts = switch(name, "u#1" = "logit_inflation.all", u = "coefficient.class_{k}.(Intercept)",
                        "c#1" = "membership.class_2.(Intercept)"))
}
parameter_ex8_11 <- function(header, name) {
  name <- tolower(name)
  if (endsWith(header, "|")) return(NA_character_)
  if (header == "Intercepts") return(if (endsWith(name, "#1")) "logit_inflation.all" else NA_character_)
  switch(name, i = "coefficient.class_{k}.(Intercept)", s = "coefficient.class_{k}.time",
         ii = NA_character_, si = "logit_inflation.common.time", "c#1" = "membership.class_2.(Intercept)")
}

parameter_rows <- function(example, to_latents) {
  printed <- .ug_results(output_lines(example), "MODEL RESULTS")
  rows <- data.frame(
    example = example,
    mplus_class = suppressWarnings(as.integer(sub("^Latent Class ", "", printed$block))),
    header = printed$header, name = printed$name,
    estimate = as.numeric(printed$estimate), se = as.numeric(printed$standard_error),
    parameter = vapply(seq_len(nrow(printed)), function(i) {
      to_latents(printed$header[[i]], printed$name[[i]]) %||% NA_character_
    }, character(1)))
  rows$flip <- startsWith(rows$parameter, "membership.")
  rows <- rows[!is.na(rows$parameter), , drop = FALSE]
  stopifnot("every kept row is free" = all(rows$se > 0))
  rows
}

versions <- unique(c(mplus_version("ex7.2"), mplus_version("ex8.11")))
stopifnot("one Mplus version" = length(versions) == 1L)
content <- list(
  fit = rbind(fit_row("ex7.2"), fit_row("ex8.11")),
  parameters = rbind(parameter_rows("ex7.2", parameter_ex7_2),
                     parameter_rows("ex8.11", parameter_ex8_11)),
  provenance = list(
    program = "Mplus", version = versions,
    generated_by = "tests/equivalence/fixtures/make-zero-inflated-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = unname(list(copy_data("ex7.2"), copy_data("ex8.11"))),
    source = paste("Mplus User's Guide examples 7.2 and 8.11, run with Mplus 9.1.1 (PROCESSORS = 1,",
                   "STARTS = 100 25): equivalence/mplus-ug-fixtures/listings/ex7.2.out and ex8.11.out")))
jsonlite::write_json(content, file.path(fixture_dir, "zero-inflated-mplus-ug.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
