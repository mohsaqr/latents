# Writes the stored references of test-two-level-factor-mixture-cluster-factor.R:
# two-level factor mixtures with a cluster factor and a random class logit,
# fmm(cluster = ) with one class of clusters, on simulated datasets.
#
#   data/two-level-factor-mixture/cluster-factor-<case>.dat
#     One dataset per case below, drawn in base R from the model's definition
#     by fmr_simulate_two_level() (helper-factor-mixture-reference.R) with the
#     generating values of fmr_two_level_designs()$factor_equal and
#     $factor_varying; with a header. The datasets are small (480 and 600
#     rows) so that the reference programs finish: on the 2000 rows of the
#     recovery designs neither did (make-two-level-factor-mixture-simulated.R).
#   fixtures/two-level-factor-mixture-cluster-factor-mplus.json
#     Mplus 9.1.1 (full licence), TYPE = TWOLEVEL MIXTURE, on every case: log
#     likelihood, parameter count, estimator and the printed MODEL RESULTS
#     rows (three decimals), in the layout of two-level-factor-mixture-mplus.json.
#     Each case runs twice: ESTIMATOR = ML with INFORMATION = OBSERVED (`se`),
#     and ESTIMATOR = MLR (`log_likelihood_mlr`, `estimate_mlr`, `se_mlr`).
#     Integration: the rule named in `mplus_rule` below, ADAPTIVE = OFF (two
#     dimensions: the cluster factor and the random class logit). Mplus starts
#     from the estimates of fmm() rounded to two decimals (STARTS = 0), as the
#     other two-level kits do: random starts under this rule do not finish.
#     It then iterates to its own maximum under its own stopping rule.
#   fixtures/two-level-factor-mixture-cluster-factor-latentgold.json
#     Latent GOLD 6.1 on the cases whose model it can state (intercepts by
#     class: the two `varying` cases and the same model on the User's Guide
#     data of ex10.4; a factor mean by class that multiplies the between
#     loadings is not linear in its parameters): log likelihood (the written
#     file, full precision) and parameter count. Two group-level continuous
#     factors (the cluster factor and the effect of the class logit) and one
#     continuous factor of the person, `lg_nodes` nodes each, from its own
#     random starts (`lg_sets` sets).
#
# Both fixtures store the inputs they were run from. The programs run one at
# a time on one thread, in a working folder under tmp/ (Latent GOLD: inside
# the Wine prefix).
#
# Run from the package root, with the package installed:
#   Rscript tests/equivalence/fixtures/make-two-level-factor-mixture-cluster-factor.R [mplus] [latentgold] [read] [case ...]
# `read` stores the cases from the outputs of an earlier run without running
# the programs again. LATENTS_SLOT names a script that limits what runs at once.
stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "helper-factor-mixture-reference.R"))
library(latents)
programs <- commandArgs(trailingOnly = TRUE)
slot <- Sys.getenv("LATENTS_SLOT", "")
run <- function(command, arguments, directory) {
  old <- setwd(directory)
  on.exit(setwd(old), add = TRUE)
  if (nzchar(slot)) system2("sh", c(slot, "local", "2", shQuote(command), shQuote(arguments))) else
    system2(command, shQuote(arguments))
}
data_folder <- file.path("tests", "equivalence", "data", "two-level-factor-mixture")
designs <- fmr_two_level_designs()
# The cases: a design's generating values, the size and the seed of the draw.
cases <- list(
  equal_60x8 = list(design = "factor_equal", n_clusters = 60L, cluster_size = 8L, seed = 201L),
  equal_40x15 = list(design = "factor_equal", n_clusters = 40L, cluster_size = 15L, seed = 202L),
  varying_60x8 = list(design = "factor_varying", n_clusters = 60L, cluster_size = 8L, seed = 201L),
  varying_40x15 = list(design = "factor_varying", n_clusters = 40L, cluster_size = 15L,
                       seed = 202L))
selected <- intersect(programs, names(cases))
if (length(selected) == 0L) selected <- names(cases)
if (!any(c("mplus", "latentgold") %in% programs)) programs <- c(programs, "mplus", "latentgold")
reuse <- "read" %in% programs
vars <- paste0("y", 1:5)
data_path <- function(name) file.path(data_folder, sprintf("cluster-factor-%s.dat", name))
invisible(lapply(names(cases), function(name) {
  case <- cases[[name]]
  data <- fmr_simulate_two_level(designs[[case$design]]$parameters, case$n_clusters,
                                 case$cluster_size, binary = FALSE, seed = case$seed)
  utils::write.table(round(data, 6), data_path(name), quote = FALSE, row.names = FALSE)
}))
read_data <- function(name) utils::read.table(data_path(name), header = TRUE)
data_entry <- function(paths) {
  lapply(paths, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}
# The fit whose rounded estimates start Mplus: the call of the test.
fit_case <- function(name) {
  do.call(fmm, c(list(read_data(name), vars, n_profiles = 2, cluster = "cluster", seed = 1),
                 designs[[cases[[name]]$design]]$arguments))
}
# ---- Mplus ------------------------------------------------------------------

mplus_rule <- Sys.getenv("LATENTS_MPLUS_RULE", "GAUSSHERMITE(50)")
# One statement per parameter, each with its start value (two decimals).
mplus_input <- function(name, fit) {
  estimate <- round(coef(fit), 2)
  value <- function(pattern) unname(estimate[sprintf(pattern, vars)])
  start <- function(statement, values) sprintf(paste0("  ", statement), values)
  equal <- identical(cases[[name]]$design, "factor_equal")
  # Mplus's last class is the reference (factor mean zero): fmm()'s first profile.
  loadings <- function(factor, level) {
    c(sprintf("  %s BY y1@1;", factor),
      sprintf("  %s BY %s*%.2f;", factor, vars[-1L], value(paste0("loading.", level, ".%s"))[-1L]))
  }
  intercepts <- function(pattern, label = "") {
    sprintf("  [%s*%.2f]%s;", vars, value(pattern), label)
  }
  # Equal intercepts: the same label in both classes.
  shared <- sprintf(" (i%d)", seq_along(vars))
  c(sprintf("TITLE: cluster factor, %s;", name),
    sprintf("DATA: FILE IS %s.dat;", name),
    "VARIABLE: NAMES ARE y1-y5 cluster; USEVARIABLES = y1-y5;",
    "  CLASSES = c(2); CLUSTER = cluster;",
    "ANALYSIS: TYPE = TWOLEVEL MIXTURE; STARTS = 0; ALGORITHM = INTEGRATION;",
    sprintf("  INTEGRATION = %s; ADAPTIVE = OFF;", mplus_rule),
    "  ESTIMATOR = ML; INFORMATION = OBSERVED; PROCESSORS = 1;",
    "  MCONVERGENCE = 0.000001; CONVERGENCE = 0.0000001;",
    "  LOGCRITERION = 0.000000001; RLOGCRITERION = 0.00000000001;",
    "  MITERATIONS = 5000;",
    "MODEL:", "  %WITHIN%", "  %OVERALL%", start("[c#1*%.2f];", estimate[["logit.profile_2"]]),
    loadings("fw", "within"),
    sprintf("  %s*%.2f;", vars, round(exp(coef(fit)[sprintf("log_unique_variance.%s", vars)]), 2)),
    if (equal) {
      start("fw*%.2f;", round(exp(coef(fit)[["log_factor_variance.within"]]), 2))
    } else {
      variance <- round(exp(coef(fit)[sprintf("log_factor_variance.within.profile_%d", 1:2)]), 2)
      c("  %c#1%", start("fw*%.2f;", variance[[2L]]), "  %c#2%", start("fw*%.2f;", variance[[1L]]))
    },
    "  %BETWEEN%", "  %OVERALL%", loadings("fb", "between"), "  y1-y5@0;",
    start("fb*%.2f;", round(coef(fit)[["factor_sd.between"]]^2, 2)),
    start("c#1*%.2f;", round(coef(fit)[["logit_effect.profile_2"]]^2, 2)),
    if (equal) {
      c("  %c#1%", start("[fb*%.2f];", estimate[["factor_mean.profile_2"]]),
        intercepts("intercept.%s", shared), "  %c#2%", "  [fb@0];",
        intercepts("intercept.%s", shared))
    } else {
      c("  [fb@0];", "  %c#1%", "  [fb@0];", intercepts("intercept.profile_2.%s"),
        "  %c#2%", "  [fb@0];", intercepts("intercept.profile_1.%s"))
    },
    "OUTPUT: TECH1 TECH8;")
}

# The printed results of one output, as make-two-level-factor-mixture-references.R reads them.
read_mplus <- function(design, path) {
  lines <- trimws(readLines(path, warn = FALSE))
  value <- function(label) as.numeric(sub(".* ", "", grep(label, lines, value = TRUE)[[1L]]))
  stopifnot("Mplus terminated normally" = any(grepl("^THE MODEL ESTIMATION TERMINATED NORMALLY",
                                                   lines)))
  block <- lines[(grep("^MODEL RESULTS$", lines)[[1L]] + 1L):
                   (grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]] - 1L)]
  carry <- function(pattern) {
    found <- grep(pattern, block)
    c(NA_character_, sub(pattern, "\\1", block[found]))[findInterval(seq_along(block), found) + 1L]
  }
  level <- carry("^(Within|Between) Level$")
  class <- carry("^(?:Latent Class (?:Pattern )?)([0-9]( [0-9])?)$|^Categorical Latent Variables$")
  section <- gsub(" +", " ", carry(
    "^(Means|Variances|Residual Variances|Intercepts|Thresholds|[A-Z0-9]+ +BY)$"))
  rows <- grep("^[A-Z0-9#$]+( +-?[0-9.]+){4}$", block)
  cells <- do.call(rbind, strsplit(block[rows], " +"))
  table <- data.frame(design = design, level = level[rows], class = class[rows],
                      section = section[rows], parameter = cells[, 1L],
                      estimate = as.numeric(cells[, 2L]), se = as.numeric(cells[, 3L]))
  list(fit = data.frame(design = design, log_likelihood = value("^H0 Value"),
                        n_parameters = value("^Number of Free Parameters"),
                        n_observations = value("^Number of observations"),
                        n_clusters = value("^Number of clusters"),
                        # Mplus replaces ML by MLR where a class logit is random.
                        estimator = sub(".* ", "", grep("^Estimator ", lines, value = TRUE)[[1L]]),
                        integration = mplus_rule,
                        elapsed = sub(".* ", "", grep("Elapsed Time", lines, value = TRUE)[[1L]])),
       # Fixed parameters have a standard error of zero.
       table = table[table$se > 0, ])
}

if ("mplus" %in% programs) {
  work <- file.path("tmp", "two-level-cluster-factor", "mplus")
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  read <- lapply(stats::setNames(nm = selected), function(name) {
    file <- file.path(work, paste0(name, ".inp"))
    robust_file <- file.path(work, paste0(name, "_mlr.inp"))
    if (reuse) {
      input <- readLines(file)
    } else {
      utils::write.table(read_data(name), file.path(work, paste0(name, ".dat")), quote = FALSE,
                         row.names = FALSE, col.names = FALSE)
      input <- mplus_input(name, fit_case(name))
      stopifnot("Mplus reads 90 characters of a line" = all(nchar(input) < 90L))
      writeLines(input, file)
      # The same input with the sandwich standard errors of MLR.
      writeLines(sub("ESTIMATOR = ML; INFORMATION = OBSERVED;", "ESTIMATOR = MLR;", input,
                     fixed = TRUE), robust_file)
      run("/Applications/Mplus/mplus", paste0(name, ".inp"), work)
      run("/Applications/Mplus/mplus", paste0(name, "_mlr.inp"), work)
    }
    ml <- read_mplus(name, file.path(work, paste0(name, ".out")))
    mlr <- read_mplus(name, file.path(work, paste0(name, "_mlr.out")))
    stopifnot("the two runs print the same rows" =
                identical(ml$table[c("level", "class", "section", "parameter")],
                          mlr$table[c("level", "class", "section", "parameter")]),
              "the two runs are ML and MLR" = identical(c(ml$fit$estimator, mlr$fit$estimator),
                                                        c("ML", "MLR")))
    ml$fit$log_likelihood_mlr <- mlr$fit$log_likelihood
    ml$table$estimate_mlr <- mlr$table$estimate
    ml$table$se_mlr <- mlr$table$se
    c(ml, list(input = input))
  })
  target <- file.path("tests", "equivalence", "fixtures",
                      "two-level-factor-mixture-cluster-factor-mplus.json")
  old <- if (file.exists(target)) jsonlite::read_json(target, simplifyVector = TRUE)
  keep <- function(table) table[!table$design %in% selected, ]
  order_cases <- function(table) table[order(match(table$design, names(cases))), ]
  inputs <- if (is.null(old)) list() else as.list(old$provenance$inputs)
  inputs[names(read)] <- lapply(read, `[[`, "input")
  jsonlite::write_json(
    list(fit = order_cases(rbind(keep(old$fit), do.call(rbind, lapply(read, `[[`, "fit")))),
         parameters = order_cases(rbind(keep(old$parameters),
                                        do.call(rbind, lapply(read, `[[`, "table")))),
         provenance = list(
           program = "Mplus", version = "9.1.1",
           generated_by = "tests/equivalence/fixtures/make-two-level-factor-mixture-cluster-factor.R",
           generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
           data = data_entry(data_path(names(cases))),
           source = paste("full Mplus 9.1.1 (Mac), run by the generating script on data it drew;",
                          "started at the estimates of fmm() rounded to two decimals (STARTS = 0);",
                          "the inputs are stored in `inputs`"),
           inputs = inputs[intersect(names(cases), names(inputs))])),
    target, auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}

# ---- Latent GOLD ------------------------------------------------------------

lg_nodes <- 30L
lg_sets <- 4L
# Intercepts and the person's factor variance by class; the cluster factor
# GCF1 (variance free, first loading one) and the effect GCF2 of the class
# logit (variance one, its coefficient free).
lg_input <- function(name, id) {
  c("//LG6.1//", "version = 6.1", "infile 'data.dat'", "", "model",
    sprintf("title '%s';", name), "options", "   maxthreads=1;", "   algorithm",
    "      tolerance=1e-010 emtolerance=1e-008 emiterations=10000 nriterations=1000;",
    "   startvalues",
    sprintf("      seed=20261220 sets=%d tolerance=1e-005 iterations=50;", lg_sets),
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    sprintf("   quadrature nodes=%d;", lg_nodes),
    "   missing excludeall;", "   output",
    sprintf("      parameters=first standarderrors estimatedvalues=model write='%s_write.txt';",
            name),
    "variables", sprintf("   groupid %s;", id),
    sprintf("   dependent %s;", paste(sprintf("%s continuous", vars), collapse = ", ")),
    "   latent GCF1 group continuous, GCF2 group continuous, Cluster nominal 2, F1 continuous;",
    "equations", "   GCF1;", "   (1) GCF2;", "   F1 | Cluster;", "   Cluster <- 1 + GCF2;",
    sprintf("   %s <- 1 | Cluster + (1) GCF1 + (1) F1;", vars[[1L]]),
    sprintf("   %s <- 1 | Cluster + GCF1 + F1;", vars[-1L]),
    sprintf("   %s;", vars), "end model")
}
lg_cases <- c(
  list(means10_4 = list(data = file.path(data_folder, "ex10.4.dat"),
                        names = c(vars, "class", "clus"), id = "clus")),
  lapply(stats::setNames(nm = grep("^varying", names(cases), value = TRUE)), function(name) {
    list(data = data_path(name), names = NULL, id = "cluster")
  }))

if ("latentgold" %in% programs) {
  wine <- Sys.getenv("WINE", file.path(Sys.getenv("HOME"),
                                       "Applications/Wine Devel.app/Contents/Resources/wine/bin/wine"))
  prefix <- Sys.getenv("WINEPREFIX", file.path(Sys.getenv("HOME"), ".wine-latentgold"))
  Sys.setenv(WINEPREFIX = prefix)
  chosen <- intersect(programs, names(lg_cases))
  if (length(chosen) == 0L) chosen <- names(lg_cases)
  target <- file.path("tests", "equivalence", "fixtures",
                      "two-level-factor-mixture-cluster-factor-latentgold.json")
  read <- lapply(stats::setNames(nm = chosen), function(name) {
    case <- lg_cases[[name]]
    work <- file.path(prefix, "drive_c", "fmmclusterfactor", name)
    input <- lg_input(name, case$id)
    if (reuse) {
      stopifnot("the stored syntax is the one that was run" =
                  identical(readLines(file.path(work, paste0(name, ".lgs"))), input))
    } else {
      unlink(work, recursive = TRUE)
      dir.create(work, recursive = TRUE)
      data <- if (is.null(case$names)) utils::read.table(case$data, header = TRUE) else
        stats::setNames(utils::read.table(case$data), case$names)
      utils::write.table(data, file.path(work, "data.dat"), quote = FALSE, row.names = FALSE,
                         sep = "\t")
      writeLines(input, file.path(work, paste0(name, ".lgs")))
      started <- Sys.time()
      run(wine, c("C:\\Program Files\\LatentGOLD6.1\\lg61.exe", paste0(name, ".lgs"), "/b",
                  "/o", paste0(name, ".lst")), work)
      writeLines(format(round(as.numeric(difftime(Sys.time(), started, units = "secs")))),
                 file.path(work, "seconds.txt"))
    }
    written <- file.path(work, paste0(name, "_write.txt"))
    stopifnot("Latent GOLD wrote its estimates" = file.exists(written))
    fields <- strsplit(readLines(written, warn = FALSE), ",", fixed = TRUE)
    statistics <- Filter(function(row) length(row) > 5L && identical(row[[5L]], "Statistics"),
                         fields)[[1L]]
    listing <- iconv(readLines(file.path(work, paste0(name, ".lst")), warn = FALSE),
                     "latin1", "UTF-8")
    count <- grep("Number of parameters", listing, value = TRUE)
    list(case = name, data = case$data, log_likelihood = as.numeric(statistics[[6L]]),
         n_parameters = as.numeric(sub(".*\\s", "", trimws(count[[1L]]))), nodes = lg_nodes,
         seconds = as.numeric(readLines(file.path(work, "seconds.txt"))), input = input)
  })
  kept <- if (file.exists(target)) jsonlite::read_json(target)$cases else list()
  kept[names(read)] <- read
  jsonlite::write_json(
    list(provenance = list(
      program = "Latent GOLD", version = "6.1",
      generated_by = "tests/equivalence/fixtures/make-two-level-factor-mixture-cluster-factor.R",
      generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      data = data_entry(unique(vapply(lg_cases, `[[`, "", "data"))),
      source = paste("Latent GOLD 6.1 under Wine, run by the generating script; each case",
                     "stores its syntax in `input`")),
      cases = kept[intersect(names(lg_cases), names(kept))]),
    target, auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
