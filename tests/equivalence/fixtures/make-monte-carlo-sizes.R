# Writes fixtures/monte-carlo-sizes-mplus.json, the stored Mplus reference of
# test-monte-carlo-sizes.R: the share of Monte Carlo samples in which AIC, BIC
# and the sample-size adjusted BIC choose one, two or three classes, at each
# of several sample sizes.
#
# Population: two normal indicators with unit variances, two classes of equal
# size whose means are (0, 0) and (distance, distance).
#
#   a  distance 4 (well separated), n = 200 and 400
#   c  distance 2.5 (overlapping), n = 100 and 250
#
# Mplus 9.1.1 MONTECARLO draws 200 samples per design and sample size (its own
# random numbers: not the samples monte_carlo() draws) and analyses each with
# one, two and three classes (equal variances across classes, ML, STARTS = 20
# 5). The same SEED gives the three analyses the same samples; the RESULTS
# file of each holds, per replication, the log likelihood and the three
# criteria. A replication counts when all three analyses returned it; the
# criterion's choice is the analysis with its smallest value.
#
# Stored: per design, sample size and criterion, the number of replications
# counted and the number choosing each number of classes.
#
# Inputs, outputs and RESULTS files are kept in equivalence/power-classes/parity.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-monte-carlo-sizes.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "parity-programs.R"))
kit <- file.path("equivalence", "power-classes", "parity")
dir.create(kit, showWarnings = FALSE, recursive = TRUE)

reps <- 200L
designs <- list(a = list(distance = 4, n = c(200L, 400L), seed = 11L),
                c = list(distance = 2.5, n = c(100L, 250L), seed = 13L))
runs <- do.call(rbind, lapply(names(designs), function(design) {
  expand.grid(design = design, n = designs[[design]]$n, k = 1:3, stringsAsFactors = FALSE)
}))
runs$name <- sprintf("design-%s-n%d-k%d", runs$design, runs$n, runs$k)

mplus_input <- function(run) {
  design <- designs[[run$design]]
  distance <- format(design$distance)
  # Start values of the analysis: the population's for two classes, the
  # pooled mean for one, a class between the two for three.
  analysis <- switch(as.character(run$k),
    "1" = c(sprintf("  [y1*%s y2*%s];", format(design$distance / 2), format(design$distance / 2))),
    "2" = c("  %c#1%", "  [y1*0 y2*0];", "  %c#2%",
            sprintf("  [y1*%s y2*%s];", distance, distance)),
    "3" = c("  %c#1%", "  [y1*0 y2*0];", "  %c#2%",
            sprintf("  [y1*%s y2*%s];", distance, distance), "  %c#3%",
            sprintf("  [y1*%s y2*%s];", format(design$distance / 2), format(design$distance / 2))))
  c(sprintf("TITLE: sample-size study, design %s, n = %d, %d classes", run$design, run$n, run$k),
    "MONTECARLO:",
    "  NAMES = y1 y2;",
    sprintf("  NOBSERVATIONS = %d;", run$n),
    sprintf("  NREPS = %d;", reps),
    sprintf("  SEED = %d;", design$seed),
    "  GENCLASSES = c(2);",
    sprintf("  CLASSES = c(%d);", run$k),
    sprintf("  RESULTS = %s.res;", run$name),
    "ANALYSIS:",
    "  TYPE = MIXTURE;",
    "  ESTIMATOR = ML;",
    "  STARTS = 20 5;",
    "  PROCESSORS = 1;",
    "MODEL POPULATION:",
    "  %OVERALL%",
    "  [c#1*0];",
    "  y1*1 y2*1;",
    "  %c#1%",
    "  [y1*0 y2*0];",
    "  %c#2%",
    sprintf("  [y1*%s y2*%s];", distance, distance),
    "MODEL:",
    "  %OVERALL%",
    "  y1*1 y2*1;",
    analysis)
}

# The RESULTS file: per replication its number, the estimates, their standard
# errors, then the number of parameters, the log likelihood, AIC, BIC and the
# adjusted BIC. One, two and three classes have 4, 7 and 10 parameters.
read_results <- function(run) {
  values <- suppressWarnings(as.numeric(scan(file.path(kit, paste0(run$name, ".res")),
                                             what = character(), quiet = TRUE)))
  n_parameters <- c(4L, 7L, 10L)[[run$k]]
  block <- 1L + 2L * n_parameters + 5L
  stopifnot("the RESULTS file holds whole replications" = length(values) %% block == 0L)
  table <- matrix(values, ncol = block, byrow = TRUE)
  stopifnot("the stored number of parameters is the model's" =
              all(table[, block - 4L] == n_parameters))
  data.frame(design = run$design, n = run$n, k = run$k, replication = as.integer(table[, 1L]),
             log_likelihood = table[, block - 3L], aic = table[, block - 2L],
             bic = table[, block - 1L], sabic = table[, block])
}

outputs <- lapply(seq_len(nrow(runs)), function(index) {
  run <- runs[index, ]
  writeLines(mplus_input(run), file.path(kit, paste0(run$name, ".inp")))
  system2("sh", c("-c", shQuote(sprintf("cd %s && %s %s.inp", shQuote(kit),
                                        shQuote(mplus_program), run$name))),
          stdout = FALSE, stderr = FALSE)
  lines <- readLines(file.path(kit, paste0(run$name, ".out")), warn = FALSE)
  stopifnot("Mplus completed the replications" = any(grepl("^MODEL FIT INFORMATION", lines)))
  list(version = mplus_version(lines), results = read_results(run))
})
versions <- unique(vapply(outputs, `[[`, character(1L), "version"))
stopifnot("one Mplus version" = length(versions) == 1L)
results <- do.call(rbind, lapply(outputs, `[[`, "results"))

criteria <- c("aic", "bic", "sabic")
cells <- unique(results[c("design", "n")])
selection <- do.call(rbind, lapply(seq_len(nrow(cells)), function(index) {
  part <- results[results$design == cells$design[[index]] & results$n == cells$n[[index]], ]
  counted <- as.integer(names(which(table(part$replication) == 3L)))
  part <- part[part$replication %in% counted, ]
  part <- part[order(part$replication, part$k), ]
  do.call(rbind, lapply(criteria, function(criterion) {
    chosen <- max.col(-matrix(part[[criterion]], ncol = 3L, byrow = TRUE), ties.method = "first")
    data.frame(design = cells$design[[index]], n = cells$n[[index]], criterion = criterion,
               n_valid = length(counted), chosen_k1 = sum(chosen == 1L),
               chosen_k2 = sum(chosen == 2L), chosen_k3 = sum(chosen == 3L))
  }))
}))
print(selection)

write_fixture(list(
  reps = reps, selection = selection,
  provenance = list(
    program = "Mplus", version = versions,
    generated_by = "tests/equivalence/fixtures/make-monte-carlo-sizes.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = "none",
    source = paste(
      "Mplus", versions, "MONTECARLO run by the generator: 200 replications per design and",
      "sample size, analysed with 1, 2 and 3 classes (TYPE = MIXTURE, ML, STARTS = 20 5,",
      "PROCESSORS = 1); inputs, outputs and RESULTS files in",
      "equivalence/power-classes/parity/design-<design>-n<n>-k<classes>"))),
  "monte-carlo-sizes-mplus.json")
