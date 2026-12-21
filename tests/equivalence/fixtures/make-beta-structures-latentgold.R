# Writes fixtures/beta-structures-latentgold.json, the stored Latent GOLD
# reference of test-beta-growth.R and test-beta-structures.R, from the Latent
# GOLD 6.1 listings of the second part of the kit equivalence/beta-regression
# (make-kit-2.R; ledger row GRO-21; README.md there: the cases, the syntax and
# the tolerances declared before running), and checks that the kit's data are
# the files in tests/equivalence/data/beta-regression-<data>.csv.
#
#   fit         case, log likelihood, number of parameters, as printed
#   parameters  case, section (`regression`, `variances`, or `latent`: the
#               variances and covariances of the continuous factors), lhs,
#               term (`1` the intercept; empty for a variance), with (a
#               second factor, or `(chol)` for an element of the factors'
#               Cholesky decomposition), class (as Latent GOLD numbers them;
#               0 where the row is not of one class), the estimate and its
#               standard error (null where Latent GOLD prints none: a
#               reference category, a fixed loading, a coefficient on its
#               bound)
#   sizes       case, class, the class size and its standard error (Profile)
#
# Run from the package root, with the kit in equivalence/:
#   Rscript tests/equivalence/fixtures/make-beta-structures-latentgold.R

kit <- file.path("equivalence", "beta-regression")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's listings are there" = dir.exists(file.path(kit, "latentgold")))
# g3 (a random intercept and slope, 50 x 50 nodes) has a model file in the
# kit and no listing: Latent GOLD did not finish it in 55 minutes.
cases <- c("g1", "g2", "g2e", "g3", "k1", "k2", "o1", "m1")
cases <- cases[file.exists(file.path(kit, "latentgold", paste0(cases, ".lst")))]
data_names <- c("g1", "g2", "g3", "k1", "o1", "m1")
data_files <- file.path("tests", "equivalence", "data",
                        sprintf("beta-regression-%s.csv", data_names))
stopifnot("the kit's data are the stored files" = identical(
  unname(tools::md5sum(file.path(kit, "data", paste0(data_names, ".csv")))),
  unname(tools::md5sum(data_files))))

# Latent GOLD prints an estimate with four decimals; a label never has them.
printed_number <- "^-?[0-9]+[.][0-9]{4}$"
read_case <- function(case) {
  lines <- readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE,
                     encoding = "latin1")
  # The listing has bytes outside ASCII in a few labels; none in what is read.
  lines <- iconv(sub("\r$", "", lines, useBytes = TRUE), "latin1", "ASCII", sub = "?")
  fields <- strsplit(lines, "\t", fixed = TRUE, useBytes = TRUE)
  statistic <- function(pattern) {
    as.numeric(trimws(fields[[grep(pattern, lines, useBytes = TRUE)[[1L]]]][[2L]]))
  }
  first <- function(pattern) {
    at <- grep(pattern, lines, useBytes = TRUE)
    if (length(at)) at[[1L]] else NA_integer_
  }
  # The parameter sections, each ending where the next begins.
  begins <- c(regression = first("^Regression Parameters"), variances = first("^Variances\t?$"),
              latent = first("^Variances / Covariances continuous latent"),
              end = min(c(first("^Paired Comparisons"), first("^Profile"), length(lines) + 1L),
                        na.rm = TRUE))
  begins <- sort(begins[!is.na(begins)])
  section_of <- function(at) {
    inside <- which(begins[-length(begins)] < at & at < begins[-1L])
    if (length(inside) == 1L) names(begins)[[inside]] else NA_character_
  }
  rows <- lapply(seq_along(fields), function(at) {
    f <- trimws(fields[[at]])
    section <- section_of(at)
    number <- which(grepl(printed_number, f))
    number <- number[number >= 3L]
    if (is.na(section) || length(number) == 0L || !nzchar(f[[1L]])) return(NULL)
    label <- f[seq_len(number[[1L]] - 1L)]
    class <- sub("^Cluster\\(([0-9]+)\\)$", "\\1", grep("^Cluster\\([0-9]+\\)$", label[-1L],
                                                        value = TRUE))
    regression <- length(label) >= 3L && identical(label[[2L]], "<-")
    with <- if (any(label == "(chol)")) "(chol)" else
      if (!regression && length(label) >= 2L && nzchar(label[[2L]]) &&
            !grepl("^Cluster", label[[2L]])) label[[2L]] else ""
    error <- if (length(f) > number[[1L]]) f[[number[[1L]] + 1L]] else "."
    data.frame(case = case, section = section, lhs = label[[1L]],
               term = if (regression) label[[3L]] else "", with = with,
               class = if (length(class)) as.integer(class[[1L]]) else 0L,
               estimate = as.numeric(f[[number[[1L]]]]),
               se = if (grepl(printed_number, error)) as.numeric(error) else NA_real_)
  })
  size_at <- first("^Size\t")
  size <- if (is.na(size_at)) numeric() else {
    values <- trimws(fields[[size_at]][-1L])
    as.numeric(values[nzchar(values)])
  }
  list(fit = data.frame(case = case, log_likelihood = statistic("^Log-likelihood \\(LL\\)\t"),
                        n_parameters = statistic("^Number of parameters \\(Npar\\)\t")),
       parameters = do.call(rbind, rows),
       sizes = if (length(size)) data.frame(case = case, class = seq_len(length(size) / 2L),
                                            size = size[c(TRUE, FALSE)],
                                            se = size[c(FALSE, TRUE)]))
}
all_cases <- lapply(cases, read_case)
bind <- function(part) do.call(rbind, lapply(all_cases, `[[`, part))
content <- list(
  fit = bind("fit"), parameters = bind("parameters"), sizes = bind("sizes"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-beta-structures-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("equivalence/beta-regression/latentgold/*.lst: Latent GOLD 6.1 Syntax under",
                   "Wine, beta dependents with continuous factors (50 quadrature nodes), a",
                   "known class in the class model, a sign restriction, and beside Gaussian",
                   "and Poisson dependents; pure ML (Bayes constants 0), tolerance 1e-12")))
stopifnot("every case has parameters" = all(cases %in% content$parameters$case),
          "no estimate is missing" = !anyNA(content$parameters$estimate))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "beta-structures-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
message("wrote ", nrow(content$fit), " cases: ", toString(cases))
print(content$parameters, row.names = FALSE)
