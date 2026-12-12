# Writes fixtures/survival-mixture-latentgold.json, the Latent GOLD 6.1
# reference of test-survival-mixture.R, from the write files of the kit
# equivalence/survival-mixtures/latentgold (syntax *.lgs, listings and write
# files in returned/; make-latentgold.R writes the syntax, run-latentgold.sh
# runs it under Wine). Each run is a survival scale type of the Syntax module
# (LG 6.1 Syntax Guide, p. 38-40) on the kit's data, with `event=event`:
#
#   <family>1     one class, time <- 1 + x
#   <family>2     two classes, Cluster <- 1 + z, time <- 1 | Cluster + x | Cluster,
#                 class-specific shape (Weibull, log-logistic) or variance
#                 (log-normal)
#   <family>2aft  the same with the `aft` option (Weibull, exponential)
#   cox1          the Cox scale type, one class; its write file also lists the
#                 baseline parameters, which are not read here
#   cox1tied      the same on times rounded up to halves (tied events)
#
# Two-class Cox runs are not stored: Latent GOLD ended none of them at a
# converged solution (the kit's README has the three attempts).
#
# Latent GOLD's metric: the exponential and Weibull coefficients are log-linear
# hazard effects (minus the accelerated failure time coefficient over the
# scale) unless `aft`; the Weibull and log-logistic "shape" is one over the
# scale of log time, the log-normal "variance" its square. `parameters` and
# `standard_errors` are the first entries of the write file's Parameters and
# Parameters-SE lines, in the order `order` states.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-survival-mixture-latentgold.R

kit <- file.path("equivalence", "survival-mixtures", "latentgold")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/survival-mixtures/latentgold is restored" = dir.exists(kit))

orders <- list(
  one = c("intercept", "x", "shape"),
  two = c("membership intercept", "membership z", "intercept 1", "intercept 2", "x 1", "x 2",
          "shape 1", "shape 2"),
  cox_one = c("intercept", "x"))
read_write <- function(name, order) {
  lines <- readLines(file.path(kit, "returned", paste0(name, "_write.txt")))
  field <- function(label) {
    line <- grep(sprintf(",%s,", label), lines, value = TRUE, fixed = TRUE)[[1L]]
    as.numeric(utils::tail(strsplit(line, ",", fixed = TRUE)[[1L]], -5L))
  }
  # An exponential run has no shape parameter.
  labels <- if (grepl("^exponential", name)) setdiff(order, c("shape", "shape 1", "shape 2")) else
    order
  list(run = name, log_likelihood = field("Statistics")[[1L]], order = labels,
       parameters = field("Parameters")[seq_along(labels)],
       standard_errors = field("Parameters-SE")[seq_along(labels)])
}
families <- c("exponential", "weibull", "lognormal", "loglogistic")
runs <- c(
  lapply(families, \(family) read_write(paste0(family, "1"), orders$one)),
  lapply(families, \(family) read_write(paste0(family, "2"), orders$two)),
  lapply(c("exponential2aft", "weibull2aft"), \(name) read_write(name, orders$two)),
  list(read_write("cox1", orders$cox_one), read_write("cox1tied", orders$cox_one)))
data_files <- file.path("tests", "equivalence", "data",
                        sprintf("survival-aft-%s.csv", c(families, "weibull-tied")))
stopifnot("run make-survival-mixture-mplus.R first: it copies the data" =
            all(file.exists(data_files)))
content <- list(
  runs = runs,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-survival-mixture-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files,
                  \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Latent GOLD 6.1 Syntax module under Wine, kit",
                   "equivalence/survival-mixtures/latentgold (*.lgs; returned/*_write.txt)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "survival-mixture-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
