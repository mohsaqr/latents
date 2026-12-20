# Writes fixtures/beta-indicators-latentgold.json, the stored Latent GOLD
# reference of test-beta-indicators.R, from the Latent GOLD 6.1 listings of
# the kit equivalence/beta-indicators/ (ledger row GRO-21; README.md there:
# the cases, Latent GOLD's form of the beta density, the tolerances declared
# before running), and checks that the kit's data are the files in
# tests/equivalence/data/beta-<case>.csv.
#
#   fit         case, log likelihood, number of parameters, as printed
#   intercepts  case, indicator, class (as Latent GOLD numbers them), the
#               intercept of the indicator in the class and its standard
#               error: the logit of the mean of a beta indicator, the mean of
#               a continuous one
#   variances   case, indicator, class, the dispersion sigma^2 of a beta
#               indicator (1 / precision) or the variance of a continuous
#               one, and its standard error
#   sizes       case, class, the class size and its standard error (Profile)
#
# Run from the package root, with the kit in equivalence/:
#   Rscript tests/equivalence/fixtures/make-beta-indicators-latentgold.R

kit <- file.path("equivalence", "beta-indicators")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's listings are there" = dir.exists(file.path(kit, "latentgold")))
cases <- c("b1", "b2", "b3", "b4")
data_files <- file.path("tests", "equivalence", "data", sprintf("beta-%s.csv", cases))
stopifnot("the kit's data are the stored files" = identical(
  unname(tools::md5sum(file.path(kit, "data", paste0(cases, ".csv")))),
  unname(tools::md5sum(data_files))))

read_case <- function(case) {
  lines <- readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE,
                     encoding = "latin1")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(pattern) {
    as.numeric(trimws(fields[[grep(pattern, lines)[[1L]]]][[2L]]))
  }
  class_of <- function(field) as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", field))
  # `y <- 1 | Cluster(k)` rows of the regression block.
  is_intercept <- vapply(fields, function(f) {
    length(f) >= 7L && identical(f[[2L]], "<-") && identical(f[[3L]], "1") &&
      identical(f[[4L]], "|") && grepl("^Cluster\\([0-9]+\\)$", f[[5L]])
  }, logical(1))
  # `y | Cluster(k)` rows of the Variances block, before the paired comparisons.
  is_variance <- vapply(fields, function(f) {
    length(f) >= 7L && nzchar(f[[1L]]) && !nzchar(f[[2L]]) && !nzchar(f[[3L]]) &&
      identical(f[[4L]], "|") && grepl("^Cluster\\([0-9]+\\)$", f[[5L]])
  }, logical(1))
  rows <- function(keep) {
    do.call(rbind, lapply(fields[keep], function(f) {
      data.frame(case = case, indicator = f[[1L]], class = class_of(f[[5L]]),
                 estimate = as.numeric(f[[6L]]), se = as.numeric(f[[7L]]))
    }))
  }
  size <- fields[[grep("^Size\t", lines)[[1L]]]][-1L]
  size <- as.numeric(size[nzchar(trimws(size))])
  list(fit = data.frame(case = case, log_likelihood = statistic("^Log-likelihood \\(LL\\)\t"),
                        n_parameters = statistic("^Number of parameters \\(Npar\\)\t")),
       intercepts = rows(is_intercept), variances = rows(is_variance),
       sizes = data.frame(case = case, class = seq_len(length(size) / 2L),
                          size = size[c(TRUE, FALSE)], se = size[c(FALSE, TRUE)]))
}
all_cases <- lapply(cases, read_case)
bind <- function(part) do.call(rbind, lapply(all_cases, `[[`, part))
content <- list(
  fit = bind("fit"), intercepts = bind("intercepts"), variances = bind("variances"),
  sizes = bind("sizes"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-beta-indicators-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("equivalence/beta-indicators/latentgold/*.lst: Latent GOLD 6.1 Syntax under",
                   "Wine, `dependent <y> beta`, pure ML (Bayes constants 0), tolerance 1e-12,",
                   "100 start sets")))
classes <- c(b1 = 2L, b2 = 3L, b3 = 2L, b4 = 2L)
indicators <- c(b1 = 1L, b2 = 3L, b3 = 1L, b4 = 1L)
stopifnot("one intercept and one variance per indicator and class" =
            all(table(content$intercepts$case)[cases] == classes * indicators) &&
            all(table(content$variances$case)[cases] == classes * indicators),
          "the class sizes sum to one" =
            all(abs(tapply(content$sizes$size, content$sizes$case, sum) - 1) < 2e-4),
          "no missing number" = !anyNA(content$fit) && !anyNA(content$intercepts) &&
            !anyNA(content$variances))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "beta-indicators-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
message("wrote ", nrow(content$fit), " cases")
