# Writes fixtures/fmm-structural-mplus-ug.json, the published reference of
# test-fmm-structural.R: the output of Mplus User's Guide example 7.20 (SEM
# mixture modeling: f1 BY y1-y3; f2 BY y4-y6; f2 ON f1, the regression and
# the factor mean and intercept free in class 1) as Muthen & Muthen post it
# with the guide (statmodel.com/usersguide, chapter7.zip, ex7.20.out, Mplus
# 8, default starts and convergence). The listing is read from the copy kept
# in JStats (tests/fixtures/mplus-ug/chapter7/), and its data are checked to
# be the rows of data/fmm-structural-ex7.20.csv.
#
# Stored: `fit` (log likelihood, free parameters, MLR scaling correction,
# AIC, BIC, entropy, as printed), `class_proportions` (the estimated model's,
# five decimals) and `parameters` (every row of MODEL RESULTS: Mplus class,
# header, name, estimate and MLR error at three decimals; `fixed` marks a
# row with no error).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-structural-ug.R [folder of the posted chapter 7 files]
arguments <- commandArgs(trailingOnly = TRUE)
posted <- if (length(arguments) > 0L) arguments[[1L]] else
  file.path("..", "JStats", "tests", "fixtures", "mplus-ug", "chapter7")
listing <- file.path(posted, "ex7.20.out")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the posted listing is there" = file.exists(listing),
          "MplusAutomation reads the listing" = requireNamespace("MplusAutomation", quietly = TRUE))
data_path <- file.path("tests", "equivalence", "data", "fmm-structural-ex7.20.csv")
ours <- utils::read.csv(data_path)
theirs <- utils::read.table(file.path(posted, "ex7.20.dat"))
stopifnot("the posted data are the rows of the stored data" =
            isTRUE(all.equal(unname(as.matrix(theirs[1:6])),
                             unname(as.matrix(ours[paste0("y", 1:6)])), tolerance = 1e-12)))
lines <- readLines(listing, warn = FALSE)
stopifnot("the listing is Mplus 8's" = identical(trimws(lines[[1L]]), "Mplus VERSION 8"))
parsed <- MplusAutomation::readModels(listing, quiet = TRUE)
table <- parsed$parameters$unstandardized
parameters <- data.frame(class = table$LatentClass, header = table$paramHeader,
                         name = table$param, estimate = table$est, se = table$se,
                         fixed = table$se == 0 | table$se == 999, stringsAsFactors = FALSE)
proportions <- parsed$class_counts$modelEstimated
jsonlite::write_json(
  list(provenance = list(
    program = "Mplus", version = "8",
    generated_by = "tests/equivalence/fixtures/make-fmm-structural-ug.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    citation = paste("Muthen, L. K., & Muthen, B. O. (2017). Mplus user's guide (8th ed.),",
                     "example 7.20; output posted at statmodel.com/usersguide (chapter7.zip)."),
    source = "ex7.20.out as posted, read unchanged",
    listing_sha256 = unname(tools::sha256sum(listing)),
    data = list(list(path = data_path, sha256 = unname(tools::sha256sum(data_path))))),
    fit = with(parsed$summaries, list(
      log_likelihood = LL, n_parameters = Parameters,
      scaling_correction = LLCorrectionFactor, aic = AIC, bic = BIC, entropy = Entropy)),
    class_proportions = data.frame(class = proportions$class, proportion = proportions$proportion),
    parameters = parameters),
  file.path("tests", "equivalence", "fixtures", "fmm-structural-mplus-ug.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
