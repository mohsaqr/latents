# Writes fixtures/three-level-latentgold.json, the stored Latent GOLD reference
# of test-three-level-latentgold.R, from the Latent GOLD 6.1 listings and
# classification files of the kit equivalence/three-level (make-data.R,
# make-kit.R, run-latentgold.sh; ledger row ML-06), and checks that the kit's
# data are the files in tests/equivalence/data/three-level-<data>.csv.
#
#   fit         case, log likelihood, number of parameters, as printed
#   parameters  case, section (`regression` or `variances`), lhs (H the cluster
#               classes, G the group classes, K the profiles, or an indicator),
#               category (of a class variable or a nominal indicator; empty for
#               a continuous one), given and given_class (the class variable
#               the row is conditional on and its class; empty and 0 for H),
#               the estimate and its standard error (null for a reference
#               category, which Latent GOLD prints as 0 with no error)
#   posteriors  by case: `clusters` (cluster, H1, ...), `groups` (gid, G1, ...)
#               and `rows` (row, K1, ...), the posterior class probabilities
#               of Latent GOLD's classification file
#
# Run from the package root, with the kit in equivalence/:
#   Rscript tests/equivalence/fixtures/make-three-level-latentgold.R

kit <- file.path("equivalence", "three-level", "latentgold")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's listings are there" = dir.exists(file.path(kit, "returned")))
cases <- c("p222", "p222r", "c222", "p322", "m232")
data_of <- c(p222 = "p222", p222r = "p222", c222 = "c222", p322 = "p322", m232 = "m232")
data_files <- file.path("tests", "equivalence", "data",
                        sprintf("three-level-%s.csv", unique(data_of)))

# The kit's data files hold the indicators of the stored files, in their order.
same_data <- vapply(unique(data_of), function(name) {
  stored <- utils::read.csv(file.path("tests", "equivalence", "data",
                                      sprintf("three-level-%s.csv", name)))
  sent <- utils::read.delim(file.path(kit, sprintf("%s.dat", name)))
  indicators <- setdiff(names(sent), c("row", "cluster", "gid"))
  isTRUE(all.equal(sent[indicators], stored[indicators], tolerance = 0,
                   check.attributes = FALSE)) &&
    identical(sent$cluster, stored$cluster)
}, logical(1))
stopifnot("the kit's data are the stored files" = all(same_data))

# Latent GOLD prints an estimate with four decimals; a label never has them.
printed_number <- "^-?[0-9]+[.][0-9]{4}$"
labelled <- "^([A-Za-z0-9_.]+)\\(([^)]+)\\)$"
read_case <- function(case) {
  lines <- readLines(file.path(kit, "returned", paste0(case, ".lst")), warn = FALSE,
                     encoding = "latin1")
  lines <- iconv(sub("\r$", "", lines, useBytes = TRUE), "latin1", "ASCII", sub = "?")
  fields <- strsplit(lines, "\t", fixed = TRUE, useBytes = TRUE)
  statistic <- function(pattern) {
    as.numeric(trimws(fields[[grep(pattern, lines, useBytes = TRUE)[[1L]]]][[2L]]))
  }
  first <- function(pattern) {
    at <- grep(pattern, lines, useBytes = TRUE)
    if (length(at)) at[[1L]] else NA_integer_
  }
  # A model with nominal indicators only has no section of variances.
  begins <- c(regression = first("^Regression Parameters"), variances = first("^Variances\t?$"),
              end = first("^Paired Comparisons"))
  begins <- sort(begins[!is.na(begins)])
  stopifnot("the listing has its parameters" = all(c("regression", "end") %in% names(begins)))
  rows <- lapply(seq_along(fields), function(at) {
    f <- trimws(fields[[at]])
    section <- names(begins)[findInterval(at, begins)][1L]
    number <- which(grepl(printed_number, f))
    number <- number[number >= 3L]
    if (at <= begins[["regression"]] || at >= begins[["end"]] || length(number) == 0L ||
          !nzchar(f[[1L]])) return(NULL)
    label <- f[seq_len(number[[1L]] - 1L)]
    given <- grep(labelled, label[-1L], value = TRUE)
    error <- if (length(f) > number[[1L]]) f[[number[[1L]] + 1L]] else "."
    data.frame(case = case, section = section,
               lhs = sub(labelled, "\\1", label[[1L]]),
               category = if (grepl(labelled, label[[1L]])) sub(labelled, "\\2", label[[1L]]) else "",
               given = if (length(given)) sub(labelled, "\\1", given[[1L]]) else "",
               given_class = if (length(given)) as.integer(sub(labelled, "\\2", given[[1L]])) else 0L,
               estimate = as.numeric(f[[number[[1L]]]]),
               se = if (grepl(printed_number, error)) as.numeric(error) else NA_real_,
               stringsAsFactors = FALSE)
  })
  posteriors <- if (identical(case, "p222r")) NULL else {
    written <- utils::read.delim(file.path(kit, "returned", paste0(case, "_posteriors.txt")),
                                 check.names = FALSE)
    # `keep` repeats the identifiers after the model's variables.
    written <- written[!duplicated(names(written))]
    columns <- function(letter) grep(sprintf("^%s#[0-9]+$", letter), names(written), value = TRUE)
    part <- function(key, letter) {
      unique_rows <- !duplicated(written[[key]])
      table <- written[unique_rows, c(key, columns(letter))]
      names(table) <- sub("#", "", names(table), fixed = TRUE)
      as.list(table)
    }
    list(clusters = part("cluster", "H"), groups = part("gid", "G"), rows = part("row", "K"))
  }
  list(fit = data.frame(case = case, log_likelihood = statistic("^Log-likelihood \\(LL\\)\t"),
                        n_parameters = statistic("^Number of parameters \\(Npar\\)\t")),
       parameters = do.call(rbind, rows), posteriors = posteriors)
}
all_cases <- stats::setNames(lapply(cases, read_case), cases)
bind <- function(part) do.call(rbind, unname(lapply(all_cases, `[[`, part)))
content <- list(
  fit = bind("fit"), parameters = bind("parameters"),
  posteriors = Filter(Negate(is.null), lapply(all_cases, `[[`, "posteriors")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-three-level-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("equivalence/three-level/latentgold/returned/*.lst and *_posteriors.txt:",
                   "Latent GOLD 6.1 Syntax under Wine; cluster classes as a group-level",
                   "latent variable, group classes as a case-level one and profiles as a",
                   "dynamic one with no [=0] or [-1] term (Syntax Guide, section 6.10);",
                   "pure ML (Bayes constants 0), tolerance 1e-12, 60 start sets; standard",
                   "errors from the observed information, robust in case p222r")))
stopifnot("every case has parameters" = all(cases %in% content$parameters$case),
          "no estimate is missing" = !anyNA(content$parameters$estimate),
          "posteriors of four cases" = length(content$posteriors) == 4L)
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "three-level-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, na = "null")
message("wrote ", nrow(content$fit), " cases: ", toString(cases))
print(content$fit, row.names = FALSE)
print(content$parameters[content$parameters$case %in% c("p222r", "m232"), ], row.names = FALSE)
str(content$posteriors$m232, give.attr = FALSE)
