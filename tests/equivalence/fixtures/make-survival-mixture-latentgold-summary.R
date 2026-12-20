# Writes fixtures/survival-mixture-latentgold-summary.json: what the Latent
# GOLD 6.1 runs of the two-class accelerated failure time mixtures report
# beside their estimates, for the comparisons of summary() and predict() in
# test-survival-mixture.R. The runs are those of
# fixtures/survival-mixture-latentgold.json (kit
# equivalence/survival-mixtures/latentgold; the listings and write files read
# here are copied to equivalence/survival-predict/latentgold):
#
#   weibull2aft, exponential2aft, lognormal2, loglogistic2
#       Cluster <- 1 + z; time <- 1 | Cluster + x | Cluster; class-specific
#       shape or variance
#
# From the write file (full precision): the classification error, the entropy
# of the posteriors (EN), ICL-BIC, the modal classification table (the sum of
# the posteriors of latent class r over the cases assigned to class c,
# `modal`, by row) and the class sizes of the Profile. From the listing (as
# printed: four decimals, p-values to two significant digits): BIC, AIC and
# SABIC, the number of parameters, and the z-value and p-value of every
# estimate, in the order `order` states (that of the other fixture).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-survival-mixture-latentgold-summary.R

kit <- file.path("equivalence", "survival-predict", "latentgold")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/survival-predict/latentgold is there" = dir.exists(kit))

order <- c("membership intercept", "membership z", "intercept 1", "intercept 2", "x 1", "x 2",
           "shape 1", "shape 2")
read_run <- function(name) {
  write <- readLines(file.path(kit, paste0(name, "_write.txt")))
  field <- function(label) {
    line <- grep(sprintf(",%s,", label), write, value = TRUE, fixed = TRUE)[[1L]]
    as.numeric(utils::tail(strsplit(line, ",", fixed = TRUE)[[1L]], -5L))
  }
  listing <- iconv(readLines(file.path(kit, paste0(name, ".lst")), warn = FALSE),
                   from = "latin1", to = "UTF-8")
  printed <- function(label) {
    line <- grep(paste0("^", label, "\t"), listing, value = TRUE)[[1L]]
    as.numeric(strsplit(line, "\t", fixed = TRUE)[[1L]][[2L]])
  }
  from <- grep("^Regression Parameters", listing)[[1L]]
  to <- grep("^Paired Comparisons", listing)[[1L]]
  rows <- strsplit(listing[seq(from + 1L, to - 1L)], "\t", fixed = TRUE)
  # An estimate's row: five label fields, then coef, s.e., z-value, p-value.
  estimated <- vapply(rows, function(row) {
    length(row) >= 9L && grepl("^-?[0-9]+\\.[0-9]+$", row[[8L]])
  }, logical(1))
  rows <- rows[estimated]
  labels <- if (grepl("^exponential", name)) setdiff(order, c("shape 1", "shape 2")) else order
  stopifnot("one listed row per estimate" = length(rows) == length(labels))
  classification <- field("ClassificationStatistics")
  modal <- classification[11:14]
  # The write file's values are the listing's, which names them.
  stopifnot(
    "classification error as listed" =
      abs(classification[[1L]] - printed("Classification errors")) < 5e-5,
    "entropy as listed" = abs(classification[[6L]] - printed("Entropy")) < 5e-5,
    "ICL-BIC as listed" = abs(classification[[9L]] - printed("ICL-BIC")) < 5e-5,
    "modal table as listed" = {
      at <- grep("Classification Table\tModal", listing)[[1L]]
      listed <- vapply(strsplit(listing[at + 2:3], "\t", fixed = TRUE),
                       function(row) as.numeric(row[2:3]), numeric(2))
      all(abs(as.vector(listed) - modal) < 5e-5)
    })
  list(run = name, order = labels,
       n_parameters = printed("Number of parameters \\(Npar\\)"),
       bic = printed("BIC \\(based on LL\\)"), aic = printed("AIC \\(based on LL\\)"),
       sabic = printed("SABIC \\(based on LL\\)"),
       classification_error = classification[[1L]], entropy = classification[[6L]],
       icl_bic = classification[[9L]], modal = modal, sizes = field("Profile")[1:2],
       z_values = vapply(rows, function(row) as.numeric(row[[8L]]), numeric(1)),
       p_values = vapply(rows, function(row) as.numeric(row[[9L]]), numeric(1)))
}
runs <- lapply(c("exponential2aft", "weibull2aft", "lognormal2", "loglogistic2"), read_run)
data_files <- file.path("tests", "equivalence", "data",
                        sprintf("survival-aft-%s.csv",
                                c("exponential", "weibull", "lognormal", "loglogistic")))
stopifnot("the data of the runs are in tests/equivalence/data" = all(file.exists(data_files)))
content <- list(
  runs = runs,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-survival-mixture-latentgold-summary.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files,
                  \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Latent GOLD 6.1 Syntax module under Wine, kit",
                   "equivalence/survival-mixtures/latentgold (*.lgs; returned/*.lst and",
                   "returned/*_write.txt, copied to equivalence/survival-predict/latentgold)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "survival-mixture-latentgold-summary.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
