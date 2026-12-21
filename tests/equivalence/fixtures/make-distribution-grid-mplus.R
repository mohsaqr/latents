# Writes fixtures/distribution-grid-mplus.json, the Mplus reference of
# test-distribution-grid.R, and the datasets it is fitted to
# (tests/equivalence/data/distribution-grid-{st1,st2,og1,og2}.csv). The data are
# drawn here in base R, the Mplus inputs are written and run here (TYPE =
# MIXTURE with DISTRIBUTION = NORMAL, TDIST, SKEWNORMAL or SKEWT, ESTIMATOR =
# ML), and SAVEDATA RESULTS is read (8 significant digits).
#
#   st1  400 units, 3 indicators, two skew-t classes of 200 (6 degrees of
#        freedom): y = location + (skew |u| + e) / sqrt(w)
#   st2  500 units, 3 indicators, classes of 0.4 and 0.6 with 4 and 10
#        degrees of freedom
#   og1  500 units, 2 indicators, ONE skew-t class (5 degrees of freedom): the
#        over-extraction design, where normal classes are fitted to skewness
#   og2  600 units, 3 indicators, two skew-normal classes of 0.5
#
# Two parts:
#   fits   two-class skew-t models with their estimates (st1, st2; full and
#          diagonal scale matrices, degrees of freedom of each class or one
#          for all, scale matrices of each class or one for all)
#   grid   class counts x distributions x structures, the log likelihood, the
#          number of parameters and BIC of every cell:
#          og1 1-2 classes, VVI and VVV; og2 and st1 1-2 classes, VVI
#          (a third class of a t or skew-t model on these data takes Mplus
#          tens of minutes a cell and seldom ends at a replicated maximum)
#
# Mplus's skew-t distribution is that of Asparouhov and Muthen (2016): its
# "Variances" and "WITH" are the scale matrix, its skew parameters the vector
# that multiplies the half-normal variable, DF the degrees of freedom.
#
# Run from the package root, Mplus at /Applications/Mplus/mplus:
#   Rscript tests/equivalence/fixtures/make-distribution-grid-mplus.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
stopifnot("Mplus is installed" = file.exists(mplus))
data_dir <- file.path("tests", "equivalence", "data")
# The folder Mplus works in. With DISTRIBUTION_GRID_WORK set, a case whose
# finished output is already there is read, not run again (a stopped run is
# taken up where it ended; `DISTRIBUTION_GRID_STAGE=inputs` writes the data and
# the inputs there and stops, so that the cases can be run side by side).
work <- Sys.getenv("DISTRIBUTION_GRID_WORK", unset = file.path(tempdir(), "distribution-grid-mplus"))
dir.create(work, showWarnings = FALSE, recursive = TRUE)

draw_skew_t <- function(seed, n, class, location, skew, sd, df) {
  set.seed(seed)
  class <- class(n)
  p <- ncol(location)
  w <- if (all(is.infinite(df))) rep(1, n) else stats::rgamma(n, df[class] / 2, df[class] / 2)
  location[class, , drop = FALSE] +
    (skew[class, , drop = FALSE] * abs(stats::rnorm(n)) +
       matrix(stats::rnorm(n * p, sd = sd), n, p)) / sqrt(w)
}
drawn <- list(
  st1 = draw_skew_t(20261231, 400L, \(n) rep(1:2, each = n / 2L), rbind(c(0, 0, 0), c(6, 5, -5)),
                    rbind(c(2, 1, 0), c(-1.5, 0, 2)), 0.7, c(6, 6)),
  st2 = draw_skew_t(20261232, 500L, \(n) sample(1:2, n, replace = TRUE, prob = c(0.4, 0.6)),
                    rbind(c(0, 0, 0), c(7, -6, 6)), rbind(c(1.5, -1, 2), c(-2, 1.5, 1)), 0.6,
                    c(4, 10)),
  og1 = draw_skew_t(20261233, 500L, \(n) rep(1L, n), rbind(c(0, 0)), rbind(c(2, 1.5)), 0.6, 5),
  og2 = draw_skew_t(20261234, 600L, \(n) rep(1:2, each = n / 2L), rbind(c(0, 0, 0), c(5, 4, -4)),
                    rbind(c(2.5, 1.5, 0), c(-2, 0, 2.5)), 0.6, c(Inf, Inf)))
datasets <- lapply(drawn, \(values) {
  stats::setNames(as.data.frame(round(values, 8L)), c("a", "b", "c")[seq_len(ncol(values))])
})
targets <- vapply(names(datasets), \(name) {
  target <- file.path(data_dir, sprintf("distribution-grid-%s.csv", name))
  utils::write.csv(datasets[[name]], target, row.names = FALSE)
  utils::write.table(datasets[[name]], file.path(work, sprintf("%s.dat", name)), row.names = FALSE,
                     col.names = FALSE)
  target
}, character(1))

structures <- data.frame(model = c("EEI", "VVI", "EEE", "VVV"),
                         variance_model = c("equal", "varying", "equal", "varying"),
                         covariance_model = c("diagonal", "diagonal", "full", "full"))
fit_cases <- data.frame(
  case = c("st1-full", "st1-diagonal", "st1-equal-df", "st1-equal-scale", "st2-full",
           "st2-diagonal"),
  data = c("st1", "st1", "st1", "st1", "st2", "st2"), n_profiles = 2L, distribution = "skew_t",
  model = c("VVV", "VVI", "VVV", "EEE", "VVV", "VVI"),
  df = c("varying", "varying", "equal", "varying", "varying", "varying"))
grid_cells <- function(data, counts, models) {
  cells <- expand.grid(n_profiles = counts, distribution = c("normal", "t", "skew_normal", "skew_t"),
                       model = models, stringsAsFactors = FALSE)
  data.frame(case = sprintf("%s-%d-%s-%s", data, cells$n_profiles, cells$model,
                            sub("_", "", cells$distribution)),
             data = data, cells, df = "varying")
}
grid_cases <- rbind(grid_cells("og1", 1:2, c("VVI", "VVV")), grid_cells("og2", 1:2, "VVI"),
                    grid_cells("st1", 1:2, "VVI"))
cases <- rbind(cbind(part = "fits", fit_cases), cbind(part = "grid", grid_cases))
cases <- cbind(cases, structures[match(cases$model, structures$model),
                                 c("variance_model", "covariance_model")])
row.names(cases) <- NULL

input <- function(case) {
  vars <- names(datasets[[case$data]])
  full <- identical(case$covariance_model, "full")
  pairs <- if (full && length(vars) > 1L) {
    vapply(seq_len(length(vars) - 1L), \(at) {
      sprintf("%s WITH %s;", vars[[at]], paste(vars[-seq_len(at)], collapse = " "))
    }, character(1))
  }
  shape <- c(if (case$distribution %in% c("skew_normal", "skew_t")) {
    sprintf("{%s};", paste(vars, collapse = " "))
  }, if (case$distribution %in% c("t", "skew_t")) {
    if (identical(case$df, "equal")) "{DF} (d);" else "{DF};"
  })
  scale <- if (identical(case$variance_model, "varying")) {
    c(sprintf("%s;", paste(vars, collapse = " ")), pairs)
  }
  in_class <- sprintf("  %s", c(sprintf("[%s];", paste(vars, collapse = " ")), scale, shape))
  classes <- unlist(lapply(seq_len(case$n_profiles), \(k) c(sprintf("  %%k#%d%%", k), in_class)))
  c(sprintf("TITLE: %s;", case$case), sprintf("DATA: FILE = %s.dat;", case$data),
    sprintf("VARIABLE: NAMES = %s;", paste(vars, collapse = " ")),
    sprintf("  CLASSES = k (%d);", case$n_profiles), "ANALYSIS: TYPE = MIXTURE;",
    sprintf("  DISTRIBUTION = %s;", c(normal = "NORMAL", t = "TDIST", skew_normal = "SKEWNORMAL",
                                      skew_t = "SKEWT")[[case$distribution]]),
    "  ESTIMATOR = ML;", "  PROCESSORS = 1;",
    if (case$n_profiles == 1L) "  STARTS = 20 5;" else "  STARTS = 40 8;",
    "  CONVERGENCE = 0.00000001;", "  LOGCRITERION = 0.0000000001;",
    "  RLOGCRITERION = 0.000000000001;", "  MCONVERGENCE = 0.0000001;", "  MITERATIONS = 10000;",
    "MODEL:", "  %OVERALL%", if (!is.null(pairs)) sprintf("  %s", pairs), classes,
    "OUTPUT: TECH1;", sprintf("SAVEDATA: RESULTS = %s-results.dat;", case$case))
}
case_list <- lapply(seq_len(nrow(cases)), \(row) as.list(cases[row, ]))
names(case_list) <- cases$case
inputs <- lapply(case_list, input)

stopifnot("Mplus input lines are under 90 characters" = all(nchar(unlist(inputs)) < 90L))
invisible(lapply(names(inputs), \(case) writeLines(inputs[[case]], file.path(work, paste0(case, ".inp")))))
if (identical(Sys.getenv("DISTRIBUTION_GRID_STAGE"), "inputs")) quit(save = "no")

# A finished output of this very input: Mplus echoes the input and ends with
# its timing block.
finished <- function(case) {
  out <- paste0(case, ".out")
  if (!file.exists(out)) return(FALSE)
  lines <- readLines(out)
  any(grepl("^\\s+Elapsed Time:", lines)) &&
    all(trimws(inputs[[case]]) %in% trimws(lines))
}
# A run is given `minutes` (DISTRIBUTION_GRID_MINUTES, default 30). One that is
# stopped there leaves the file <case>.stopped, has no results, and is in the
# fixture as a cell Mplus did not end normally (`stopped`): a t model of data
# without heavy tails sends Mplus's degrees of freedom upwards without end.
minutes <- as.numeric(Sys.getenv("DISTRIBUTION_GRID_MINUTES", unset = "30"))
run <- function(case) {
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  marker <- paste0(case, ".stopped")
  if (!finished(case) && !file.exists(marker)) {
    unlink(paste0(case, c(".out", "-results.dat")))
    status <- system2(mplus, paste0(case, ".inp"), stdout = FALSE, timeout = 60 * minutes)
    if (status == 124L) writeLines(sprintf("stopped after %s minutes", minutes), marker)
    stopifnot("Mplus ran" = status %in% c(0L, 124L))
  }
  if (file.exists(marker)) return(list(lines = readLines(marker), results = NULL, stopped = TRUE))
  lines <- readLines(paste0(case, ".out"))
  list(lines = lines,
       results = if (file.exists(paste0(case, "-results.dat"))) {
         scan(paste0(case, "-results.dat"), quiet = TRUE)
       })
}

# The printed MODEL RESULTS as one row per estimate: class, section, name,
# estimate (three decimals). The skew and degrees-of-freedom block follows the
# class logit under its own "Latent Class" headings.
read_printed <- function(lines) {
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]]
  body <- lines[seq(from + 1L, to - 1L)]
  body <- body[nzchar(trimws(body))]
  numeric_row <- grepl("^\\s+\\S+\\s+-?[0-9.]+\\s+[0-9.]+\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", body)
  class_row <- grepl("^Latent Class [0-9]+", body)
  block_row <- grepl("^(Categorical Latent Variables|Skew and Df Parameters)", body)
  section_row <- !numeric_row & !class_row & !block_row & !grepl("Two-Tailed|Estimate", body)
  last <- function(is_heading) c(NA_character_, trimws(body[is_heading]))[cumsum(is_heading) + 1L]
  section <- ifelse(cumsum(block_row) > 0L & last(block_row) == "Skew and Df Parameters", "Skew",
                    gsub("\\s+", " ", last(section_row | block_row)))
  fields <- strsplit(trimws(body[numeric_row]), "\\s+")
  data.frame(class = as.integer(sub("Latent Class ", "", last(class_row)))[numeric_row],
             section = section[numeric_row],
             name = vapply(fields, `[[`, character(1), 1L),
             estimate = as.numeric(vapply(fields, `[[`, character(1), 2L)))
}
# The fit statistics as printed (three decimals), and how the run ended.
read_summary <- function(case, lines) {
  printed <- function(pattern) {
    line <- grep(pattern, lines, value = TRUE)
    if (length(line) == 0L) NA_real_ else as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", line[[1L]]))
  }
  data.frame(
    case = case$case, log_likelihood = printed("^\\s+H0 Value"),
    n_parameters = printed("Number of Free Parameters"),
    bic = printed("^\\s+Bayesian \\(BIC\\)"),
    terminated_normally = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)),
    stopped = any(grepl("^stopped after", lines)),
    replicated = (case$n_profiles == 1L && !any(grepl("^stopped after", lines))) ||
      any(grepl("BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)),
    # A warning of the run that qualifies its estimates, kept word for word.
    flagged = any(grepl("NON-POSITIVE DEFINITE|NOT TRUSTWORTHY|FIXED TO AVOID SINGULARITY|SADDLE POINT",
                        lines)))
}
# RESULTS of a two-class skew-t model: per class the means, the scale matrix
# by rows of its lower triangle (the variances alone when diagonal), the skews
# and the degrees of freedom; then the class logit; then the standard errors;
# then the number of parameters, the log likelihood, AIC, BIC and three more
# values. The order is checked against the printed results on every run.
read_fit <- function(case, output) {
  vars <- names(datasets[[case$data]])
  printed <- read_printed(output$lines)
  full <- identical(case$covariance_model, "full")
  lower <- if (full) which(upper.tri(diag(3L), diag = TRUE), arr.ind = TRUE) else cbind(row = 1:3, col = 1:3)
  per_class <- function(class) {
    rbind(
      data.frame(parameter = "location", class = class, indicator = vars, indicator_2 = NA_character_,
                 section = "Means", name = toupper(vars)),
      data.frame(parameter = "scale", class = class, indicator = vars[lower[, "row"]],
                 indicator_2 = vars[lower[, "col"]],
                 section = ifelse(lower[, "row"] == lower[, "col"], "Variances",
                                  sprintf("%s WITH", toupper(vars[lower[, "row"]]))),
                 name = toupper(vars[lower[, "col"]])),
      data.frame(parameter = "skew", class = class, indicator = vars, indicator_2 = NA_character_,
                 section = "Skew", name = toupper(vars)),
      data.frame(parameter = "df", class = class, indicator = NA_character_,
                 indicator_2 = NA_character_, section = "Skew", name = "DF"))
  }
  layout <- rbind(per_class(1L), per_class(2L))
  # A parameter held equal across the classes is in RESULTS once, at class 1.
  shared <- layout$class == 2L &
    ((layout$parameter == "df" & identical(case$df, "equal")) |
       (layout$parameter == "scale" & identical(case$variance_model, "equal")))
  n_own <- sum(!shared)
  own <- output$results[seq_len(n_own)]
  logit_estimate <- output$results[[n_own + 1L]]
  tail_values <- output$results[2L * (n_own + 1L) + 1:4]
  cell <- paste(layout$parameter, layout$indicator, layout$indicator_2)
  estimates <- numeric(nrow(layout))
  estimates[!shared] <- own
  estimates[shared] <- estimates[match(cell[shared], cell)]
  shown <- printed$estimate[match(paste(layout$class, layout$section, layout$name),
                                  paste(printed$class, printed$section, printed$name))]
  logit <- printed$estimate[printed$name == "K#1"]
  stopifnot("RESULTS has the length the layout implies" = length(output$results) == 2L * (n_own + 1L) + 7L,
            "every estimate of RESULTS is found in the printed results" = !anyNA(shown),
            "RESULTS has the estimates in the assumed order" = all(abs(shown - estimates) < 5.1e-4),
            "the class logit follows the classes' estimates" = abs(logit - logit_estimate) < 5.1e-4)
  first <- stats::plogis(logit_estimate)
  list(parameters = rbind(
    data.frame(case = case$case, layout[c("parameter", "class", "indicator", "indicator_2")],
               estimate = estimates),
    data.frame(case = case$case, parameter = "proportion", class = 1:2, indicator = NA_character_,
               indicator_2 = NA_character_, estimate = c(first, 1 - first))),
    precise = tail_values)
}
# The last block of RESULTS: number of parameters, log likelihood, AIC, BIC and
# three more values, 8 significant digits; checked against the printed values.
precise_statistics <- function(summary, results) {
  summary$digits <- 3L
  if (is.null(results) || !summary$terminated_normally || length(results) < 7L) return(summary)
  values <- results[length(results) - 6:3]
  matches <- isTRUE(values[[1L]] == summary$n_parameters) &&
    isTRUE(abs(values[[2L]] - summary$log_likelihood) < 5.1e-4) &&
    isTRUE(abs(values[[4L]] - summary$bic) < 5.1e-4)
  # A RESULTS file of another layout keeps the printed three decimals.
  if (!matches) return(summary)
  summary$log_likelihood <- values[[2L]]
  summary$bic <- values[[4L]]
  summary$digits <- 8L
  summary
}

results <- lapply(case_list, \(case) {
  message(format(Sys.time(), "%H:%M:%S"), " ", case$case)
  output <- run(case$case)
  summary <- precise_statistics(read_summary(case, output$lines), output$results)
  parameters <- if (identical(case$part, "fits")) {
    stopifnot("a compared fit ended normally at a replicated maximum" =
                summary$terminated_normally && summary$replicated)
    read_fit(case, output)$parameters
  }
  list(fit = summary, parameters = parameters,
       version = if (isTRUE(output$stopped)) NA_character_ else {
         sub("^Mplus VERSION ([0-9.]+).*$", "\\1", grep("^Mplus VERSION", output$lines, value = TRUE)[[1L]])
       })
})
# The inputs and outputs are kept in the kit (equivalence/over-extraction, not
# part of the package) when it is there, or in the folder named.
keep <- Sys.getenv("DISTRIBUTION_GRID_OUTPUTS", unset = if (dir.exists(file.path(
  "equivalence", "over-extraction"))) file.path("equivalence", "over-extraction", "mplus") else "")
if (nzchar(keep) && normalizePath(keep, mustWork = FALSE) != normalizePath(work)) {
  dir.create(keep, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(work, pattern = "\\.(inp|out|dat|stopped)$", full.names = TRUE), keep, overwrite = TRUE)
}
version <- unique(stats::na.omit(vapply(results, `[[`, character(1), "version")))
stopifnot("one Mplus version" = length(version) == 1L)
bind <- function(part) {
  table <- do.call(rbind, lapply(results, `[[`, part))
  rownames(table) <- NULL
  table
}

content <- list(
  cases = cases, fit = bind("fit"), parameters = bind("parameters"),
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-distribution-grid-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Mplus", version, "(full), TYPE = MIXTURE, ESTIMATOR = ML, DISTRIBUTION = NORMAL,",
                   "TDIST, SKEWNORMAL and SKEWT, STARTS = 40 8 (20 5 with one class); statistics and",
                   "estimates from SAVEDATA RESULTS (8 significant digits); inputs in `inputs`,",
                   "written and run by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "distribution-grid-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
