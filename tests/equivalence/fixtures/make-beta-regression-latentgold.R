# Writes fixtures/beta-regression-latentgold.json, the stored Latent GOLD
# reference of test-beta-regression.R, from the Latent GOLD 6.1 listings of
# the kit equivalence/beta-regression/ (ledger row GRO-21; README.md there:
# the cases, Latent GOLD's form of the beta density, the tolerances declared
# before running), and checks that the kit's data are the files in
# tests/equivalence/data/beta-regression-<data>.csv.
#
#   fit           case, log likelihood, number of parameters, as printed
#   coefficients  case, term (`1` the intercept, or the predictor), class (as
#                 Latent GOLD numbers them; 0 for a coefficient shared by the
#                 classes), the coefficient of the logit of the mean and its
#                 standard error
#   variances     case, class (0 for a shared one), the dispersion sigma^2
#                 (1 / precision) and its standard error
#   sizes         case, class, the class size and its standard error (Profile)
#
# Run from the package root, with the kit in equivalence/:
#   Rscript tests/equivalence/fixtures/make-beta-regression-latentgold.R

kit <- file.path("equivalence", "beta-regression")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's listings are there" = dir.exists(file.path(kit, "latentgold")))
cases <- c("r1", "r1e", "r2", "r4")
data_names <- c("r1", "r2", "r3", "r4")
data_files <- file.path("tests", "equivalence", "data",
                        sprintf("beta-regression-%s.csv", data_names))
stopifnot("the kit's data are the stored files" = identical(
  unname(tools::md5sum(file.path(kit, "data", paste0(data_names, ".csv")))),
  unname(tools::md5sum(data_files))))

read_case <- function(case) {
  lines <- readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE,
                     encoding = "latin1")
  lines <- sub("\r$", "", lines, useBytes = TRUE)
  fields <- strsplit(lines, "\t", fixed = TRUE, useBytes = TRUE)
  statistic <- function(pattern) {
    as.numeric(trimws(fields[[grep(pattern, lines, useBytes = TRUE)[[1L]]]][[2L]]))
  }
  class_of <- function(field) {
    if (!nzchar(field)) 0L else as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", field))
  }
  dependent <- function(f) length(f) >= 7L && f[[1L]] %in% c("y", "yield")
  # The parameters end where the paired comparisons begin; those repeat the
  # terms with a Wald statistic in place of the estimate.
  first_variances <- grep("^Variances", lines, useBytes = TRUE)[[1L]]
  first_paired <- grep("^Paired Comparisons", lines, useBytes = TRUE)[[1L]]
  # `y <- term | Cluster(k)` and `y <- term` rows of the regression block.
  is_coefficient <- vapply(seq_along(fields), function(at) {
    f <- fields[[at]]
    at < first_variances && dependent(f) && identical(f[[2L]], "<-")
  }, logical(1))
  # `y | Cluster(k)` and `y` rows of the Variances block.
  is_variance <- vapply(seq_along(fields), function(at) {
    f <- fields[[at]]
    at > first_variances && at < first_paired && dependent(f) && !nzchar(f[[2L]]) &&
      !nzchar(f[[3L]])
  }, logical(1))
  size <- fields[[grep("^Size\t", lines, useBytes = TRUE)[[1L]]]][-1L]
  size <- as.numeric(size[nzchar(trimws(size))])
  list(fit = data.frame(case = case, log_likelihood = statistic("^Log-likelihood \\(LL\\)\t"),
                        n_parameters = statistic("^Number of parameters \\(Npar\\)\t")),
       coefficients = do.call(rbind, lapply(fields[is_coefficient], function(f) {
         data.frame(case = case, term = f[[3L]], class = class_of(f[[5L]]),
                    estimate = as.numeric(f[[6L]]), se = as.numeric(f[[7L]]))
       })),
       variances = do.call(rbind, lapply(fields[is_variance], function(f) {
         data.frame(case = case, class = class_of(f[[5L]]),
                    estimate = as.numeric(f[[6L]]), se = as.numeric(f[[7L]]))
       })),
       sizes = data.frame(case = case, class = seq_len(length(size) / 2L),
                          size = size[c(TRUE, FALSE)], se = size[c(FALSE, TRUE)]))
}
all_cases <- lapply(cases, read_case)
bind <- function(part) do.call(rbind, lapply(all_cases, `[[`, part))
content <- list(
  fit = bind("fit"), coefficients = bind("coefficients"), variances = bind("variances"),
  sizes = bind("sizes"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-beta-regression-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("equivalence/beta-regression/latentgold/*.lst: Latent GOLD 6.1 Syntax under",
                   "Wine, `dependent <y> beta` regressed on a predictor, pure ML (Bayes",
                   "constants 0), tolerance 1e-12, 100 start sets")))
stopifnot(
  "coefficients: two intercepts and two slopes, or one shared slope" =
    identical(as.vector(table(content$coefficients$case)[cases]), c(4L, 3L, 4L, 4L)),
  "variances: one per class, or one shared" =
    identical(as.vector(table(content$variances$case)[cases]), c(2L, 1L, 2L, 2L)),
  "the class sizes sum to one" =
    all(abs(tapply(content$sizes$size, content$sizes$case, sum) - 1) < 2e-4),
  "no missing number" = !anyNA(content$fit) && !anyNA(content$coefficients) &&
    !anyNA(content$variances))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "beta-regression-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
message("wrote ", nrow(content$fit), " cases")
