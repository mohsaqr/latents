# Writes fixtures/survival-mixture-mplus-posteriors.json: the class
# probabilities Mplus 9.1.1 saves for two survival mixtures, and what its
# output states of the classes, for the comparisons of predict() and
# summary() in test-survival-mixture.R. The runs are in the kit
# equivalence/survival-predict/mplus (run-all.sh; inputs *p.inp, the inputs
# of equivalence/survival-mixtures/mplus with SAVEDATA: SAVE = CPROBABILITIES;
# FORMAT = F16.10):
#
#   exponential2p   two-class mixture with a baseline hazard constant over one
#                   interval (the exponential mixture), ML; data
#                   survival-aft-exponential.csv
#   cox2mlp         two-class Cox mixture, ML; data survival-aft-weibull.csv
#
# Per run: the log likelihood, AIC, BIC, sample-size adjusted BIC and entropy
# as printed (three decimals), the class counts based on the estimated model
# (five decimals) and on the most likely class, the slope of x in Mplus's
# class 1 (which names its classes), and per row of the data, in the data's
# order, the saved probability of class 1 (ten decimals) and the most likely
# class.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-survival-mixture-mplus-posteriors.R

kit <- file.path("equivalence", "survival-predict", "mplus")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/survival-predict/mplus is there" = dir.exists(kit))

read_run <- function(run, data_file) {
  lines <- readLines(file.path(kit, paste0(run, ".out")))
  value <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  counts <- function(heading) {
    at <- grep(heading, lines, fixed = TRUE)[[1L]]
    rows <- grep("^\\s+[12]\\s+[0-9.]+\\s+[0-9.]+\\s*$", lines[at + 1:12], value = TRUE)[1:2]
    vapply(strsplit(trimws(rows), "\\s+"), function(fields) as.numeric(fields[[2L]]),
           numeric(1))
  }
  slope_at <- grep("^Latent Class 1", lines)
  slope_at <- slope_at[slope_at > grep("^MODEL RESULTS", lines)[[1L]]][[1L]]
  slope <- grep("^\\s+X\\s", lines[slope_at + 1:6], value = TRUE)[[1L]]
  saved <- utils::read.table(file.path(kit, paste0(run, ".sav")),
                             col.names = c("t", "x", "z", "tc", "cprob1", "cprob2", "class"))
  data <- utils::read.csv(data_file)
  stopifnot("the saved rows are the data's, in order" =
              nrow(saved) == nrow(data) && all(abs(saved$t - data$time) < 1e-4) &&
              all(abs(saved$x - data$x) < 1e-4),
            "full Mplus 9.1.1" = any(grepl("^Mplus VERSION 9.1.1", lines)))
  list(run = run, log_likelihood = value("H0 Value"),
       n_parameters = value("Number of Free Parameters"),
       aic = value("Akaike \\(AIC\\)"), bic = value("Bayesian \\(BIC\\)"),
       sabic = value("Sample-Size Adjusted BIC"), entropy = value("^\\s+Entropy"),
       counts_model = counts("BASED ON THE ESTIMATED MODEL"),
       counts_most_likely = counts("BASED ON THEIR MOST LIKELY LATENT CLASS MEMBERSHIP"),
       slope_class_1 = as.numeric(strsplit(trimws(slope), "\\s+")[[1L]][[2L]]),
       cprob1 = saved$cprob1, class = saved$class)
}
data_files <- file.path("tests", "equivalence", "data",
                        c("survival-aft-exponential.csv", "survival-aft-weibull.csv"))
runs <- list(read_run("exponential2p", data_files[[1L]]), read_run("cox2mlp", data_files[[2L]]))
content <- list(
  runs = runs,
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-survival-mixture-mplus-posteriors.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files,
                  \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Mplus 9.1.1 (Mac), kit equivalence/survival-predict/mplus",
                   "(*p.inp, *p.out, *p.sav; run-all.sh)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "survival-mixture-mplus-posteriors.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
