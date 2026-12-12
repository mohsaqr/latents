# Writes fixtures/multilevel-random-mplus.json and
# fixtures/multilevel-random-latentgold.json, the stored references of
# test-multilevel-random.R, from the kit equivalence/multilevel-parametric,
# and copies the kit's data to tests/equivalence/data/multilevel-random-*.csv.
#
# Mplus (TYPE = TWOLEVEL MIXTURE, ALGORITHM = INTEGRATION, MLR):
#   runs        run, model, data, integration points, log likelihood, free
#               parameters, as printed
#   parameters  run, level (Within, Between, Categorical.Latent.Within, ...),
#               class, header, name, estimate and standard error as printed
#   The runs of mplus/*.out are by the Mplus 9.1.1 Demo (inputs beside them;
#   `_fine` at 40 integration points and tighter convergence criteria); those
#   of mplus/full/ are User's Guide examples 10.1 and 10.6 as posted, run by
#   the full Mplus 9.1.1 (kit equivalence/mplus-ug-fixtures/runs).
# Latent GOLD 6.1 (Syntax, group-level continuous factors, Newton-Raphson to
# 1e-12, non-adaptive Gauss-Hermite with `nodes` points per factor: 15 and 50,
# and 15 and 25 for the model with two factors):
#   runs        run, model, data, nodes, log likelihood, free parameters, the
#               write file's Parameters and Parameters-SE lines in their order
#   The order of each model's parameters is stated in test-multilevel-random.R.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-multilevel-random.R

kit <- file.path("equivalence", "multilevel-parametric")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/multilevel-parametric is restored" = dir.exists(kit))
fixtures <- file.path("tests", "equivalence", "fixtures")

# --- data -------------------------------------------------------------------
sets <- c("lpa", "rega", "regb", "regg", "ex106", "ex101")
data_paths <- file.path("tests", "equivalence", "data", sprintf("multilevel-random-%s.csv", sets))
stopifnot(all(file.copy(file.path(kit, "data", paste0(sets, ".csv")), data_paths,
                        overwrite = TRUE)))
data_provenance <- lapply(data_paths, \(path) {
  list(path = path, sha256 = unname(tools::sha256sum(path)))
})
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")

# --- Mplus ------------------------------------------------------------------
mplus_runs <- data.frame(
  run = c("lpa", "lpa_fine", "lca2", "lca2_fine", "lca3", "lca3_fine", "ex106", "ex106_fine",
          "rega", "rega_fine", "regb", "regb_fine", "regg", "regg_fine", "ex101"),
  model = c("lpa", "lpa", "lca2", "lca2", "lca3", "lca3", "ex106", "ex106",
            "rega", "rega", "regb", "regb", "regg", "regg", "ex101"),
  data = c("lpa", "lpa", "ex106", "ex106", "ex106", "ex106", "ex106", "ex106",
           "rega", "rega", "regb", "regb", "regg", "regg", "ex101"),
  file = c("ml04_lpa.out", "ml04_lpa_fine.out", "ml04_lca2.out", "ml04_lca2_fine.out",
           "ml04_lca3.out", "ml04_lca3_fine.out", "full/ex10.6.out", "ml04_ex106_fine.out",
           "reg09_a.out", "reg09_a_fine.out", "reg09_b.out", "reg09_b_fine.out",
           "reg10.out", "reg10_fine.out", "full/ex10.1.out"))
mplus_runs <- mplus_runs[file.exists(file.path(kit, "mplus", mplus_runs$file)), ]

read_mplus <- function(file) {
  path <- file.path(kit, "mplus", file)
  model <- MplusAutomation::readModels(path, what = c("summaries", "parameters"), quiet = TRUE)
  stopifnot("the Mplus run ended normally" = !is.null(model$summaries$LL),
            "the Mplus run has its parameters" = !is.null(model$parameters$unstandardized))
  lines <- readLines(path, warn = FALSE)
  points <- grep("Number of integration points", lines, value = TRUE)
  list(summary = model$summaries, parameters = model$parameters$unstandardized,
       points = as.integer(sub("^.*points\\s+", "", points[[1L]])),
       program = trimws(lines[[1L]]))
}
mplus_read <- lapply(mplus_runs$file, read_mplus)
mplus_runs$integration_points <- vapply(mplus_read, \(run) run$points, integer(1))
mplus_runs$log_likelihood <- vapply(mplus_read, \(run) run$summary$LL, numeric(1))
mplus_runs$n_parameters <- vapply(mplus_read, \(run) as.integer(run$summary$Parameters), integer(1))
mplus_runs$program <- vapply(mplus_read, \(run) run$program, character(1))
mplus_parameters <- do.call(rbind, lapply(seq_along(mplus_read), \(i) {
  rows <- mplus_read[[i]]$parameters
  # readModels() converts the parameter column's types: the factor named F
  # comes back as "FALSE".
  data.frame(run = mplus_runs$run[[i]], level = rows$BetweenWithin, class = rows$LatentClass,
             header = rows$paramHeader, name = sub("^FALSE$", "F", as.character(rows$param)),
             estimate = rows$est, se = rows$se)
}))
jsonlite::write_json(list(
  runs = mplus_runs, parameters = mplus_parameters,
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-multilevel-random.R",
    generated_at = stamp, data = data_provenance,
    source = paste("Mplus 9.1.1 Demo runs of the kit equivalence/multilevel-parametric/mplus",
                   "(inputs written by make-kit.R); User's Guide examples 10.1 and 10.6",
                   "(posted inputs and data) run by the full Mplus 9.1.1, mplus/full/"))),
  file.path(fixtures, "multilevel-random-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")

# --- Latent GOLD -------------------------------------------------------------
latentgold_runs <- expand.grid(nodes = c(15L, 50L),
                               model = c("lpa", "lca2", "lca3", "lca3x", "rega", "regb", "regg"),
                               stringsAsFactors = FALSE)
# The two-factor model's finer run has 25 x 25 nodes (50 x 50 takes hours).
latentgold_runs$nodes[latentgold_runs$model == "regb" & latentgold_runs$nodes == 50L] <- 25L
latentgold_runs$data <- c(lpa = "lpa", lca2 = "ex106", lca3 = "ex106", lca3x = "ex106",
                          rega = "rega", regb = "regb", regg = "regg")[latentgold_runs$model]
latentgold_runs$file <- sprintf("%s_n%d", c(
  lpa = "ml04_lpa", lca2 = "ml04_lca2", lca3 = "ml04_lca3", lca3x = "ml04_lca3x",
  rega = "reg09_a", regb = "reg09_b", regg = "reg10")[latentgold_runs$model], latentgold_runs$nodes)
latentgold_runs$run <- sprintf("%s_n%d", latentgold_runs$model, latentgold_runs$nodes)
written <- file.path(kit, "latentgold", "returned", paste0(latentgold_runs$file, "_write.txt"))
latentgold_runs <- latentgold_runs[file.exists(written), ]

read_write <- function(file) {
  lines <- readLines(file.path(kit, "latentgold", "returned", paste0(file, "_write.txt")),
                     warn = FALSE)
  field <- function(label) {
    line <- grep(sprintf(",%s,", label), lines, value = TRUE, fixed = TRUE)[[1L]]
    as.numeric(utils::tail(strsplit(line, ",", fixed = TRUE)[[1L]], -5L))
  }
  parameters <- field("Parameters")
  list(log_likelihood = field("Statistics")[[1L]], n_parameters = length(parameters),
       parameters = parameters, standard_errors = field("Parameters-SE"))
}
jsonlite::write_json(list(
  runs = lapply(seq_len(nrow(latentgold_runs)), \(i) {
    c(as.list(latentgold_runs[i, c("run", "model", "data", "nodes")]),
      read_write(latentgold_runs$file[[i]]))
  }),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-multilevel-random.R",
    generated_at = stamp, data = data_provenance,
    source = paste("Latent GOLD 6.1 Syntax module under Wine, kit",
                   "equivalence/multilevel-parametric/latentgold (*.lgs written by make-kit.R;",
                   "returned/*_write.txt)"))),
  file.path(fixtures, "multilevel-random-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE)
