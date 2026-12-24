# Writes the stored references of test-fmm-search-sweep.R from the fmm() search
# sweep kept in equivalence/fmm-search-sweep/ (README.md there): 48 data sets,
# 316 models, each run by Mplus 9.1.1 (STARTS = 500 125) and 98 of them by
# Latent GOLD 6.1 (200 or 400 start sets), and fitted by fmm() with its
# defaults before (latents 1.8.13) and after the changes to its search.
#
#   fixtures/fmm-search-sweep-mplus.json       Mplus: log likelihood (eight
#       significant digits, SAVEDATA: RESULTS), parameter count, how many of
#       the 125 final-stage starts reached the best log likelihood, whether the
#       solution is inadmissible (a variance below zero, a factor covariance
#       matrix that is not positive definite, a class-membership coefficient
#       at infinity), the smallest class; for the inadmissible ones, the same
#       from the run with every variance kept above zero (MODEL CONSTRAINT)
#       where that run ended
#   fixtures/fmm-search-sweep-latentgold.json  Latent GOLD: log likelihood
#       (sixteen digits), parameter count, active constraints (a variance on
#       its bound), the smallest class
#
# Both carry, for every model, the log likelihood fmm() reported in the sweep
# before and after (`latents_before`, `latents_after`: recorded, not judged
# by the test) and `test`, whether the test fits the model again. The data
# sets of the models the test fits are copied to tests/equivalence/data/.
#
# Run from the package root, after collect.R:
#   Rscript tests/equivalence/fixtures/make-fmm-search-sweep.R BEFORE AFTER
# (the tags of the two sweeps; equivalence/fmm-search-sweep/collected/ holds
# table-BEFORE.csv and table-AFTER.csv).

args <- commandArgs(trailingOnly = TRUE)
kit <- file.path("equivalence", "fmm-search-sweep")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/fmm-search-sweep is restored" = dir.exists(kit),
          "the tags of the two sweeps are given" = length(args) == 2L)
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
read <- function(tag) {
  utils::read.csv(file.path(kit, "collected", sprintf("table-%s.csv", tag)),
                  stringsAsFactors = FALSE)
}
before <- read(args[[1L]])
after <- read(args[[2L]])
models <- utils::read.csv(file.path(kit, "models.csv"), stringsAsFactors = FALSE)
stopifnot("the two sweeps are of the same models" = identical(before$cell, after$cell))

# The models the test fits again: continuous indicators with a Mplus run.
# With two classes those the sweep fitted in at most `limit` seconds, cheapest
# first until `budget` seconds are spent; with three or four classes (the
# second pool of starts) the `n_larger` cheapest.
limit <- 60
budget <- 900
n_larger <- 4L
usable <- after$kind == "continuous" & !is.na(after$seconds) & !is.na(after$ll) &
  !is.na(after$mplus_ll)
cost <- ifelse(usable & after$K == 2L & after$seconds <= limit, after$seconds, Inf)
ranked <- order(cost)
chosen <- ranked[cumsum(cost[ranked]) <= budget]
larger <- which(usable & after$K >= 3L)
larger <- utils::head(larger[order(after$seconds[larger])], n_larger)
after$test <- seq_len(nrow(after)) %in% c(chosen, larger)

copy_data <- function(dataset) {
  target <- file.path(data_dir, sprintf("fmm-search-sweep-%s.csv", dataset))
  stopifnot(file.copy(file.path(kit, "data", paste0(dataset, ".csv")), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
}
inputs <- lapply(sort(unique(after$dataset[after$test])), copy_data)

switches <- models[match(after$model, models$model),
                   c("loadings", "variance_model", "intercepts", "factor_variances")]
common <- data.frame(
  cell = after$cell, dataset = after$dataset, model = after$model, K = after$K, q = after$q,
  n = after$n, d = after$d, kind = after$kind, switches,
  latents_before = before$ll, latents_after = after$ll,
  latents_after_converged = after$converged, latents_after_smallest_class = after$min_share,
  latents_seconds = after$seconds, test = after$test, stringsAsFactors = FALSE)

# How fmm()'s log likelihood in the sweep stands to each program's, stated
# once here and declared by the test. Mplus's is known to eight significant
# digits (half a unit of the eighth is 5e-8 of the value at most), Latent
# GOLD's to sixteen.
mplus_tolerance <- 6e-8
latentgold_tolerance <- 1e-9
relation <- function(ours, theirs, tolerance, inadmissible, label) {
  gap <- (ours - theirs) / abs(theirs)
  ifelse(is.na(gap), NA_character_,
         ifelse(abs(gap) <= tolerance, "equal",
                ifelse(gap > 0, "latents higher",
                       ifelse(inadmissible %in% TRUE, label, "latents lower"))))
}
common$mplus_relation <- relation(after$ll, after$mplus_ll, mplus_tolerance, after$mplus_improper,
                                  "Mplus inadmissible")
# Why Mplus's best solution is no factor mixture, where it is not.
common$mplus_inadmissible <- ifelse(
  !(after$mplus_improper %in% TRUE), NA_character_,
  ifelse(after$mplus_min_variance < 0, "a variance below zero",
         ifelse(after$mplus_factor_determinant %in% NA | after$mplus_factor_determinant >= 0,
                "a class-membership coefficient at infinity",
                "a factor covariance matrix that is not positive definite")))
# A bounded run that ended with every variance above 1e-4 is an interior
# solution fmm() can report; one with a variance at zero is on the bound
# fmm() sets aside (boundary = "exclude").
bounded_interior <- !is.na(after$bounded_ll) & after$bounded_min_variance > 1e-4
common$bounded_relation <- relation(after$ll, after$bounded_ll, mplus_tolerance, !bounded_interior,
                                    "Mplus variance at zero")
common$latentgold_relation <- relation(after$ll, after$lg_ll, latentgold_tolerance,
                                       after$lg_constraints > 0, "Latent GOLD variance at its bound")

stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
provenance <- function(program, version, source) {
  list(program = program, version = version,
       generated_by = "tests/equivalence/fixtures/make-fmm-search-sweep.R",
       generated_at = stamp, data = inputs, source = source)
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path(fixture_dir, name), auto_unbox = TRUE,
                       digits = NA, pretty = TRUE, na = "null")
}

mplus <- cbind(common, after[c(
  "mplus_ll", "mplus_npar", "mplus_replicated", "mplus_final", "mplus_normal",
  "mplus_improper", "mplus_min_variance", "mplus_factor_determinant", "mplus_largest_logit",
  "mplus_min_share", "bounded_ll",
  "bounded_replicated", "bounded_normal", "bounded_min_variance", "bounded_min_share")])
mplus <- mplus[!is.na(mplus$mplus_ll), ]
write_fixture(
  list(tolerance = mplus_tolerance, cells = mplus,
       provenance = provenance(
         "Mplus", "9.1.1",
         paste("equivalence/fmm-search-sweep/mplus/*.out and *-results.dat (STARTS = 500 125;",
               "STITERATIONS = 20; MCONVERGENCE = 1e-9; LOGCRITERION = 1e-10), and",
               "mplus-bounded/ for the models rerun with MODEL CONSTRAINT keeping every",
               "variance above zero; read by collect.R"))),
  "fmm-search-sweep-mplus.json")

latentgold <- cbind(common, after[c("lg_ll", "lg_npar", "lg_constraints", "lg_min_share")])
latentgold <- latentgold[!is.na(latentgold$lg_ll), ]
write_fixture(
  list(tolerance = latentgold_tolerance, cells = latentgold,
       provenance = provenance(
         "Latent GOLD", "6.1",
         paste("equivalence/fmm-search-sweep/latentgold/returned/*.lst and *_write.txt",
               "(seed 20261223, 200 or 400 start sets, tolerance 1e-12; bayes constants 0);",
               "read by collect.R"))),
  "fmm-search-sweep-latentgold.json")
print(table(mplus = common$mplus_relation, useNA = "ifany"))
print(table(bounded = common$bounded_relation, useNA = "ifany"))
print(table(latentgold = common$latentgold_relation, useNA = "ifany"))
cat(sprintf("%d models with Mplus, %d with Latent GOLD; the test fits %d again (%.0f s in the sweep)\n",
            nrow(mplus), nrow(latentgold), sum(after$test), sum(after$seconds[after$test])))
