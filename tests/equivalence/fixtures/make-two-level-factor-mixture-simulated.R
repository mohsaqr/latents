# Writes the stored references of test-two-level-factor-mixture-simulated.R:
#
#   data/two-level-factor-mixture/simulated-<design>.dat
#     One dataset per design of fmr_two_level_designs()
#     (helper-factor-mixture-reference.R) with classes of clusters, seed 101, drawn in base R from the
#     model's definition by fmr_simulate_two_level(); with a header.
#   fixtures/two-level-factor-mixture-simulated-mplus.json
#     Mplus 9.1.1 (full licence), TYPE = TWOLEVEL MIXTURE, on the two
#     simulated datasets with classes of clusters: log likelihood, parameter
#     count, estimator and the printed MODEL RESULTS rows (three decimals),
#     in the layout of two-level-factor-mixture-mplus.json. The continuous
#     design has no numerical integration; the binary one integrates with
#     GAUSSHERMITE(30), the rule under which Mplus reached latents' value on
#     the User's Guide data (equivalence/two-level-factor-mixture/README.md).
#     The two designs with a cluster factor are not run: under the rule that
#     agrees with latents (INTEGRATION = STANDARD(50), ADAPTIVE = OFF, 2500
#     points) Mplus's EM had not converged on the 2000 rows of factor_equal
#     after 573 iterations and 58 minutes of its first final-stage start.
#   fixtures/two-level-factor-mixture-latentgold.json
#     Latent GOLD 6.1 on the designs with classes of clusters, for the User's
#     Guide data (ex10.4, ex10.5) and the two simulated datasets: log
#     likelihood (the written file, full precision) and parameter count.
#     The designs with a cluster factor and a random class logit are not
#     run: with two continuous group-level factors (30 nodes each) Latent
#     GOLD had not finished the 1000 rows of ex10.4 after 34 minutes.
#
# Both fixtures store the inputs they were run from. The programs run one at
# a time on one thread, in a working folder under tmp/ (Latent GOLD: inside
# the Wine prefix).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-two-level-factor-mixture-simulated.R [mplus] [latentgold] [read] [case ...]
# `read` stores the Latent GOLD cases from the outputs of an earlier run
# (left in the Wine prefix) without running the program again.
stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "helper-factor-mixture-reference.R"))
programs <- commandArgs(trailingOnly = TRUE)
if (length(programs) == 0L) programs <- c("mplus", "latentgold")
slot <- Sys.getenv("LATENTS_SLOT", "")
run <- function(command, arguments, directory) {
  old <- setwd(directory)
  on.exit(setwd(old), add = TRUE)
  if (nzchar(slot)) system2(slot, c("local", "2", shQuote(command), shQuote(arguments))) else
    system2(command, shQuote(arguments))
}
data_folder <- file.path("tests", "equivalence", "data", "two-level-factor-mixture")
designs <- fmr_two_level_designs()[c("classes_continuous", "classes_binary")]
vars_of <- function(design) {
  sprintf("%s%d", if (design$model$binary) "u" else "y", seq_along(design$parameters$within))
}
data_path <- function(name) file.path(data_folder, sprintf("simulated-%s.dat", name))
invisible(lapply(names(designs), function(name) {
  design <- designs[[name]]
  data <- fmr_simulate_two_level(design$parameters, design$n_clusters, design$cluster_size,
                                 binary = design$model$binary, seed = 101L)
  utils::write.table(round(data, 6), data_path(name), quote = FALSE,
                     row.names = FALSE)
}))
data_entry <- function(paths) {
  lapply(paths, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}

# ---- Mplus ------------------------------------------------------------------

mplus_analysis <- function(rule, starts) {
  c(sprintf("ANALYSIS: TYPE = TWOLEVEL MIXTURE; STARTS = %s;", starts), rule,
    "  ESTIMATOR = ML; INFORMATION = OBSERVED; PROCESSORS = 1;",
    "  MCONVERGENCE = 0.000001; CONVERGENCE = 0.0000001;",
    "  LOGCRITERION = 0.0000001; RLOGCRITERION = 0.0000000001;",
    "  MITERATIONS = 5000;")
}
mplus_cells <- function(statement) {
  unlist(lapply(c("%cb#1.c#1%", "%cb#1.c#2%", "%cb#2.c#1%", "%cb#2.c#2%"), function(cell) {
    c(paste0("  ", cell), paste0("  ", statement))
  }))
}
mplus_inputs <- list(
  classes_continuous = c(
    "VARIABLE: NAMES ARE y1-y5 cluster; USEVARIABLES = y1-y5;",
    "  CLASSES = cb(2) c(2); CLUSTER = cluster; BETWEEN = cb;",
    mplus_analysis(NULL, "80 20"),
    "MODEL:", "  %WITHIN%", "  %OVERALL%", "  fw BY y1-y5;", "  %BETWEEN%", "  %OVERALL%",
    "  y1-y5@0;", mplus_cells("[y1-y5];")),
  classes_binary = c(
    "VARIABLE: NAMES ARE u1-u6 cluster; USEVARIABLES = u1-u6;",
    "  CATEGORICAL = u1-u6; CLASSES = cb(2) c(2); BETWEEN = cb;",
    "  CLUSTER = cluster;",
    mplus_analysis(c("  ALGORITHM = INTEGRATION;", "  INTEGRATION = GAUSSHERMITE(30);"), "16 4"),
    "MODEL:", "  %WITHIN%", "  %OVERALL%", "  f BY u1-u6;", "  [f@0];", "  %BETWEEN%",
    "  %OVERALL%", mplus_cells("[u1$1-u6$1];"),
    "MODEL c:", "  %WITHIN%", "  %c#1%", "  f;", "  %c#2%", "  f;"))

# The printed results of one output, as make-two-level-factor-mixture-references.R reads them.
read_mplus <- function(design, path) {
  lines <- trimws(readLines(path, warn = FALSE))
  value <- function(label) as.numeric(sub(".* ", "", grep(label, lines, value = TRUE)[[1L]]))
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
  replicated <- grep("^THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)
  list(fit = data.frame(design = design, log_likelihood = value("^H0 Value"),
                        n_parameters = value("^Number of Free Parameters"),
                        estimator = sub(".* ", "", grep("^Estimator ", lines, value = TRUE)[[1L]]),
                        best_replicated = length(replicated) > 0L),
       # Fixed parameters have a standard error of zero.
       table = table[table$se > 0, ])
}

if ("mplus" %in% programs) {
  work <- file.path("tmp", "two-level-simulated", "mplus")
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  read <- lapply(names(mplus_inputs), function(name) {
    data <- utils::read.table(data_path(name), header = TRUE)
    utils::write.table(data, file.path(work, paste0(name, ".dat")), quote = FALSE,
                       row.names = FALSE, col.names = FALSE)
    input <- c(sprintf("TITLE: simulated %s;", name), sprintf("DATA: FILE IS %s.dat;", name),
               mplus_inputs[[name]], "OUTPUT: TECH1;")
    stopifnot("Mplus reads 90 characters of a line" = all(nchar(input) < 90L))
    writeLines(input, file.path(work, paste0(name, ".inp")))
    run("/Applications/Mplus/mplus", paste0(name, ".inp"), work)
    c(read_mplus(name, file.path(work, paste0(name, ".out"))), list(input = input))
  })
  jsonlite::write_json(
    list(fit = do.call(rbind, lapply(read, `[[`, "fit")),
         parameters = do.call(rbind, lapply(read, `[[`, "table")),
         provenance = list(
           program = "Mplus", version = "9.1.1",
           generated_by = "tests/equivalence/fixtures/make-two-level-factor-mixture-simulated.R",
           generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
           data = data_entry(data_path(names(mplus_inputs))),
           source = paste("full Mplus 9.1.1 (Mac), run by the generating script on data it drew",
                          "(seed 101); the inputs are stored in `inputs`"),
           inputs = stats::setNames(lapply(read, `[[`, "input"), names(mplus_inputs)))),
    file.path("tests", "equivalence", "fixtures", "two-level-factor-mixture-simulated-mplus.json"),
    auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}

# ---- Latent GOLD ------------------------------------------------------------

lg_model <- function(name, data, id, dependent, latent, equations, nodes) {
  c("//LG6.1//", "version = 6.1", sprintf("infile '%s'", data), "", "model",
    sprintf("title '%s';", name), "options", "   maxthreads=1;", "   algorithm",
    "      tolerance=1e-012 emtolerance=1e-010 emiterations=10000 nriterations=1000;",
    "   startvalues", "      seed=20261218 sets=40 tolerance=1e-005 iterations=250;",
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    if (!is.null(nodes)) sprintf("   quadrature nodes=%d;", nodes),
    "   missing excludeall;", "   output",
    sprintf("      parameters=first standarderrors estimatedvalues=model write='%s_write.txt';",
            name),
    "variables", sprintf("   groupid %s;", id), sprintf("   dependent %s;", dependent),
    "   latent", sprintf("      %s;", latent), "equations", paste0("   ", equations),
    "end model")
}
lg_continuous <- function(items, mean_by) {
  c(sprintf("%s <- 1 | %s + (1) F1;", items[[1L]], mean_by),
    sprintf("%s <- 1 | %s + F1;", items[-1L], mean_by), sprintf("%s;", items))
}
lg_classes <- function(name, data, id, items, binary) {
  lg_model(
    name, data, id,
    paste(sprintf("%s %s", items, if (binary) "ordinal" else "continuous"), collapse = ", "),
    "GClass group nominal 2, Cluster nominal 2, F1 continuous",
    c("GClass <- 1;", "Cluster <- 1;", if (binary) {
      c("F1 | Cluster;", sprintf("%s <- 1 | Cluster GClass + (1) F1;", items[[1L]]),
        sprintf("%s <- 1 | Cluster GClass + F1;", items[-1L]))
    } else c("F1;", lg_continuous(items, "Cluster GClass"))),
    if (binary) 100L else 50L)
}
y <- paste0("y", 1:5)
lg_cases <- list(
  classes10_4 = list(data = file.path(data_folder, "ex10.4.dat"),
                     names = c(y, "class", "clus"),
                     input = function(name) lg_classes(name, "data.dat", "clus", y, FALSE)),
  ug10_5 = list(data = file.path(data_folder, "ex10.5.dat"),
                names = c(paste0("u", 1:8), "dumb", "dum", "clus"),
                input = function(name) lg_classes(name, "data.dat", "clus", paste0("u", 1:8), TRUE)),
  classes_continuous = list(data = data_path("classes_continuous"), names = NULL,
                            input = function(name) lg_classes(name, "data.dat", "cluster", y, FALSE)),
  classes_binary = list(data = data_path("classes_binary"), names = NULL,
                        input = function(name) {
                          lg_classes(name, "data.dat", "cluster", paste0("u", 1:6), TRUE)
                        }))

if ("latentgold" %in% programs) {
  wine <- Sys.getenv("WINE", file.path(Sys.getenv("HOME"),
                                       "Applications/Wine Devel.app/Contents/Resources/wine/bin/wine"))
  prefix <- Sys.getenv("WINEPREFIX", file.path(Sys.getenv("HOME"), ".wine-latentgold"))
  Sys.setenv(WINEPREFIX = prefix)
  reuse <- "read" %in% programs
  selected <- setdiff(programs, c("mplus", "latentgold", "read"))
  cases <- if (length(selected) > 0L) lg_cases[selected] else lg_cases
  target <- file.path("tests", "equivalence", "fixtures", "two-level-factor-mixture-latentgold.json")
  read <- lapply(names(cases), function(name) {
    case <- cases[[name]]
    work <- file.path(prefix, "drive_c", "fmmtwolevel", name)
    input <- case$input(name)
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
      run(wine, c("C:\\Program Files\\LatentGOLD6.1\\lg61.exe", paste0(name, ".lgs"), "/b",
                  "/o", paste0(name, ".lst")), work)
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
         n_parameters = as.numeric(sub(".*\\s", "", trimws(count[[1L]]))), input = input)
  })
  names(read) <- names(cases)
  # A run of some cases replaces those cases of the stored fixture.
  kept <- if (length(selected) > 0L && file.exists(target)) {
    jsonlite::read_json(target)$cases
  } else list()
  kept[names(read)] <- read
  jsonlite::write_json(
    list(provenance = list(
      program = "Latent GOLD", version = "6.1",
      generated_by = "tests/equivalence/fixtures/make-two-level-factor-mixture-simulated.R",
      generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      data = data_entry(unique(vapply(lg_cases, `[[`, "", "data"))),
      source = paste("Latent GOLD 6.1 under Wine, run by the generating script; each case",
                     "stores its syntax in `input`")),
      cases = kept),
    target, auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
