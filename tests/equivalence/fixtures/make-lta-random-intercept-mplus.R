# Writes fixtures/lta-random-intercept-mplus.json, the Mplus references of
# test-lta-random-intercept.R, and the data sets the test reads
# (data/lta-random-intercept-{a,b,c,d,e}.csv, copies of the kit
# equivalence/ri-lta/simulated, whose README gives their designs).
#
# Model: lta(random_intercept = TRUE) with binary items (Muthen & Asparouhov
# 2022), logit P(u = 1 | state s, eta) = nu[s, item] + lambda[item] * eta,
# eta ~ N(0, 1), one stationary transition matrix. In Mplus: f BY the items
# with a loading per item equal over occasions, f@1, [f@0]; thresholds equal
# over occasions within a class (nu = -threshold); the class logits and
# their regressions equal over occasions.
#
# Two sources:
#   a, b, c   full Mplus 9.1.1, run here (inputs, outputs and saved results
#             in equivalence/parity-lta/ri-mplus/), ML and MLR,
#             INTEGRATION = GAUSSHERMITE(50). a: 2 states, 4 occasions, 4
#             items, 1000 persons; b: 3 states, 3 occasions, 5 items, 1500
#             persons; c: a with 15% of the responses missing.
#   d, e      Mplus Demo 9.1.1 runs of the kit equivalence/ri-lta/mplus-demo
#             (2 states, 2 occasions, 2 items; 2000 and 10000 persons), ML and
#             MLR, INTEGRATION = GAUSSHERMITE(30); read from the kit's
#             reference.csv, which holds the saved results at eight digits.
#
# Every estimate is read from the saved results file (eight digits) and must
# round to the value printed in the output. Tables of the fixture:
#   fit        case, log_likelihood, n_parameters
#   parameter  case, quantity, value, se: the kit's canonical form (states by
#              decreasing mean intercept, `rank1` the highest; loadings with a
#              positive sum): nu[rank r,item] and lambda[item] with standard
#              errors, initial_prob[rank r] and
#              transition_prob[rank r->rank r'] without.
#
# Run from the package root, with equivalence/ restored; each Mplus run holds
# one of the two local slots when SLOT names the lock script:
#   Rscript tests/equivalence/fixtures/make-lta-random-intercept-mplus.R
kit <- file.path("equivalence", "ri-lta")
work <- file.path("equivalence", "parity-lta", "ri-mplus")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists(kit))
dir.create(work, showWarnings = FALSE, recursive = TRUE)
mplus <- "/Applications/Mplus/mplus"
slot <- Sys.getenv("SLOT")
datasets <- c("a", "b", "c", "d", "e")
data_path <- function(dataset) {
  file.path("tests", "equivalence", "data", sprintf("lta-random-intercept-%s.csv", dataset))
}
stopifnot(file.copy(file.path(kit, "simulated", paste0(datasets, ".csv")),
                    data_path(datasets), overwrite = TRUE))

# ---- the full-Mplus runs ----------------------------------------------------

#' The Mplus input of one case
#' @param case File stem.
#' @param items Item names of the long data.
#' @param n_states,n_occasions Size of the chain.
#' @param estimator "ML" or "MLR".
#' @param incomplete Whether responses are missing (coded 9 in the file).
#' @return The input as lines, each under 90 characters.
mplus_input <- function(case, items, n_states, n_occasions, estimator, incomplete) {
  occasions <- seq_len(n_occasions)
  wide <- function(occasion) sprintf("u%d%d", occasion, seq_along(items))
  classes <- sprintf("c%d", occasions)
  free <- seq_len(n_states - 1L)
  moves <- expand.grid(from = free, to = free)
  later <- occasions[-1L]
  c(sprintf("TITLE: %s;", case),
    sprintf("DATA: FILE = %s.dat;", sub("_.*$", "", case)),
    "VARIABLE:",
    "  NAMES = id",
    sprintf("    %s%s", vapply(occasions, \(t) paste(wide(t), collapse = " "), ""),
            rep(c("", ";"), c(n_occasions - 1L, 1L))),
    sprintf("  USEVARIABLES = %s-%s;", wide(1L)[1L], wide(n_occasions)[length(items)]),
    sprintf("  CATEGORICAL = %s-%s;", wide(1L)[1L], wide(n_occasions)[length(items)]),
    if (incomplete) "  MISSING = ALL (9);",
    sprintf("  CLASSES = %s;", paste(sprintf("%s(%d)", classes, n_states), collapse = " ")),
    "ANALYSIS:", "  TYPE = MIXTURE;", sprintf("  ESTIMATOR = %s;", estimator),
    "  ALGORITHM = INTEGRATION;", "  INTEGRATION = GAUSSHERMITE(50);",
    "  STARTS = 20 5;", "  STITERATIONS = 20;", "  PROCESSORS = 1;",
    "  LOGCRITERION = 1E-9;", "  RLOGCRITERION = 1E-12;", "  MCONVERGENCE = 1E-8;",
    "  MITERATIONS = 5000;",
    "MODEL:", "  %OVERALL%",
    # One stationary transition matrix: the logits of every later class
    # variable and their regressions on the one before are equal.
    unlist(lapply(free, \(to) sprintf("  [c%d#%d] (a%d);", later, to, to))),
    unlist(Map(\(from, to) sprintf("  c%d#%d ON c%d#%d (b%d%d);", later, to, later - 1L, from,
                                   to, from), moves$from, moves$to)),
    unlist(lapply(occasions, \(t) sprintf("  f BY %s* (p%d);", wide(t), seq_along(items)))),
    "  f@1; [f@0];",
    unlist(lapply(occasions, \(t) c(
      sprintf("MODEL c%d:", t),
      unlist(lapply(seq_len(n_states), \(state) c(
        sprintf("  %%c%d#%d%%", t, state),
        sprintf("  [%s$1] (t%d%d);", wide(t), state, seq_along(items)))))))),
    "OUTPUT: TECH1;", sprintf("SAVEDATA: RESULTS = %s.res;", case))
}

#' Wide data file of one data set (one row per person, 9 for a missing response)
write_wide <- function(dataset) {
  long <- utils::read.csv(data_path(dataset))
  items <- setdiff(names(long), c("id", "time"))
  wide <- stats::reshape(long, direction = "wide", idvar = "id", timevar = "time",
                         v.names = items, sep = "_")
  stopifnot("one row per person" = nrow(wide) == length(unique(long$id)))
  utils::write.table(replace(wide, is.na(wide), 9), file.path(work, paste0(dataset, ".dat")),
                     row.names = FALSE, col.names = FALSE)
  list(items = items, n_occasions = length(unique(long$time)))
}

run_mplus <- function(case) {
  if (file.exists(file.path(work, paste0(case, ".res")))) return(invisible(case))
  command <- sprintf("cd %s && %s %s %s.inp %s.out > %s.log 2>&1", shQuote(work),
                     if (nzchar(slot)) paste(shQuote(slot), "local 2") else "", mplus, case,
                     case, case)
  system(command)
  invisible(case)
}

output_lines <- function(case) {
  gsub("\r", "", readLines(file.path(work, paste0(case, ".out")), warn = FALSE), fixed = TRUE)
}

#' Printed estimate and standard error of the first results line of a name
#' under a heading, below the line `after`
printed <- function(lines, after, heading, name) {
  lines <- lines[seq.int(which(trimws(lines) == "MODEL RESULTS")[1L], length(lines))]
  lines <- lines[seq.int(which(trimws(lines) == after)[1L], length(lines))]
  at <- which(trimws(lines) == heading)[1L]
  stopifnot("results heading not found" = !is.na(at))
  rest <- lines[seq.int(at + 1L, length(lines))]
  hit <- grep(paste0("^\\s+", gsub("$", "\\$", name, fixed = TRUE), "\\s"), rest)[1L]
  as.numeric(strsplit(trimws(rest[hit]), "\\s+")[[1L]][2:3])
}

#' One full-Mplus case in the fixture's tables
#'
#' The saved results hold the free parameters in TECH1 order: loadings,
#' thresholds by class and item, the class logits, their regressions (by
#' origin, then destination). Each is checked against the printed value.
parse_case <- function(case, items, n_states, n_occasions) {
  lines <- output_lines(case)
  stopifnot("estimation terminated normally" =
              any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines, fixed = TRUE)),
            "the best log likelihood was replicated" =
              !any(grepl("NOT BEEN REPLICATED", lines, fixed = TRUE)))
  free <- seq_len(n_states - 1L)
  n_items <- length(items)
  moves <- expand.grid(to = free, from = free)
  chain <- "Categorical Latent Variables"
  where <- rbind(
    data.frame(after = "MODEL RESULTS", heading = "F        BY",
               name = sprintf("U1%d", seq_len(n_items))),
    do.call(rbind, lapply(seq_len(n_states), \(state) data.frame(
      after = "MODEL RESULTS", heading = sprintf("Latent Class C1#%d", state),
      name = sprintf("U1%d$1", seq_len(n_items))))),
    data.frame(after = chain, heading = "Means",
               name = c(sprintf("C1#%d", free), sprintf("C2#%d", free))),
    data.frame(after = chain, heading = sprintf("C2#%d     ON", moves$to),
               name = sprintf("C1#%d", moves$from)))
  n_parameters <- nrow(where)
  saved <- scan(file.path(work, paste0(case, ".res")), quiet = TRUE)
  estimate <- saved[seq_len(n_parameters)]
  error <- saved[n_parameters + seq_len(n_parameters)]
  shown <- t(mapply(\(after, heading, name) printed(lines, after, heading, name),
                    where$after, where$heading, where$name))
  stopifnot("the saved results hold the free parameters, then their errors, then the count" =
              isTRUE(all.equal(saved[[2L * n_parameters + 1L]], n_parameters)),
            "each saved estimate rounds to the printed one" =
              max(abs(estimate - shown[, 1L])) < 5.1e-4,
            "each saved standard error rounds to the printed one" =
              max(abs(error - shown[, 2L])) < 5.1e-4)
  log_likelihood <- saved[[2L * n_parameters + 2L]]
  shown_likelihood <- as.numeric(sub(".* ", "", grep("H0 Value", lines, value = TRUE)[1L]))
  stopifnot("the saved log likelihood rounds to the printed one" =
              abs(log_likelihood - shown_likelihood) < 5.1e-4 * max(1, abs(log_likelihood) / 1e4))
  loading <- seq_len(n_items)
  threshold <- n_items + seq_len(n_states * n_items)
  # nu = -threshold; rows are the classes.
  nu <- -matrix(estimate[threshold], n_states, n_items, byrow = TRUE)
  nu_se <- matrix(error[threshold], n_states, n_items, byrow = TRUE)
  logits <- estimate[-c(loading, threshold)]
  softmax <- function(v) exp(v) / sum(exp(v))
  initial <- softmax(c(logits[free], 0))
  intercept <- logits[n_states - 1L + free]
  slope <- matrix(logits[2L * (n_states - 1L) + seq_len(nrow(moves))], n_states - 1L,
                  byrow = TRUE)
  # slope[from, to]: the regression of destination `to` on origin `from`.
  transition <- t(vapply(seq_len(n_states), \(from) {
    softmax(c(intercept + if (from < n_states) slope[from, ] else 0, 0))
  }, numeric(n_states)))
  environment <- new.env()
  sys.source(file.path(kit, "ri-functions.R"), envir = environment)
  canonical <- environment$canonical_table(nu, estimate[loading], initial, transition, items,
                                           nu_se = nu_se, lambda_se = error[loading])
  list(fit = data.frame(case = case, log_likelihood = log_likelihood,
                        n_parameters = n_parameters),
       parameter = cbind(case = case, canonical))
}

designs <- list(a = list(n_states = 2L, incomplete = FALSE),
                b = list(n_states = 3L, incomplete = FALSE),
                c = list(n_states = 2L, incomplete = TRUE))
full <- do.call(c, lapply(names(designs), \(dataset) {
  design <- designs[[dataset]]
  shape <- write_wide(dataset)
  lapply(c("ml", "mlr"), \(estimator) {
    case <- sprintf("%s_ri_%s", dataset, estimator)
    writeLines(mplus_input(case, shape$items, design$n_states, shape$n_occasions,
                           toupper(estimator), design$incomplete),
               file.path(work, paste0(case, ".inp")))
    run_mplus(case)
    parse_case(case, shape$items, design$n_states, shape$n_occasions)
  })
}))

# ---- the Demo runs of the kit -------------------------------------------------
demo <- utils::read.csv(file.path(kit, "mplus-demo", "reference.csv"))
demo <- subset(demo, grepl("_ri_ml(r)?_gh$", case))
demo$case <- sub("_gh$", "", demo$case)
wide_fit <- function(rows, quantity) {
  stats::setNames(rows$value[rows$quantity == quantity], rows$case[rows$quantity == quantity])
}
demo_fit <- subset(demo, form == "fit")
demo_cases <- unique(demo$case)
fit <- rbind(do.call(rbind, lapply(full, `[[`, "fit")),
             data.frame(case = demo_cases,
                        log_likelihood = unname(wide_fit(demo_fit, "loglik")[demo_cases]),
                        n_parameters = unname(wide_fit(demo_fit, "n_parameters")[demo_cases])))
parameter <- rbind(do.call(rbind, lapply(full, `[[`, "parameter")),
                   subset(demo, form == "canonical", select = c(case, quantity, value, se)))
row.names(fit) <- row.names(parameter) <- NULL
stopifnot("ten cases, each with its parameters" = nrow(fit) == 10L &&
            setequal(parameter$case, fit$case) && !anyNA(parameter$value))

jsonlite::write_json(
  list(provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-lta-random-intercept-mplus.R",
    generated_at = format(Sys.Date()),
    data = lapply(data_path(datasets), \(path) list(path = path,
                                                    sha256 = unname(tools::sha256sum(path)))),
    source = paste(
      "a, b, c: full Mplus 9.1.1, equivalence/parity-lta/ri-mplus/<case>.{inp,out,res},",
      "TYPE = MIXTURE, ESTIMATOR = ML and MLR, ALGORITHM = INTEGRATION, INTEGRATION =",
      "GAUSSHERMITE(50), STARTS = 20 5. d, e: Mplus Demo 9.1.1,",
      "equivalence/ri-lta/mplus-demo/<case>_gh.{inp,out,res}, INTEGRATION =",
      "GAUSSHERMITE(30), STARTS = 400 100.")),
    fit = fit, parameter = parameter),
  file.path("tests", "equivalence", "fixtures", "lta-random-intercept-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
