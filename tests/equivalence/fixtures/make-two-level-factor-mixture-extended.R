# Writes the stored reference of test-two-level-factor-mixture-extended.R:
# Mplus 9.1.1 on the two-level factor mixtures of tlx_designs()
# (helper-two-level-factor-mixture-extended.R): unique variances by profile,
# covariates, and binary, ordinal and count indicators.
#
#   data/two-level-factor-mixture/extended-<design>.dat
#     One data set per design, drawn in base R from the model's definition by
#     tlx_simulate(), with a header.
#   fixtures/two-level-factor-mixture-extended-mplus.json
#     Per design: log likelihood, parameter count and the estimates with their
#     standard errors under the names of coef(), from two runs, ESTIMATOR = ML
#     with INFORMATION = OBSERVED (`se`) and ESTIMATOR = MLR (`se_mlr`), and the
#     input of the first. The columns that end in `_tight`, and
#     `log_likelihood_tight`, are from a second pair of runs.
#   fixtures/two-level-factor-mixture-extended-tight/
#     The inputs, the outputs and the saved results of that second pair. Only
#     the convergence criteria differ, a hundred times smaller, and SAVEDATA
#     RESULTS gives eight digits instead of the three decimals of the output.
#     The data files that `inputs` writes there for Mplus are not stored: they
#     are those of data/two-level-factor-mixture without the header.
#
# Mplus starts at the estimates of fmm() rounded to two decimals (STARTS = 0)
# and iterates to its own maximum under its own stopping rule. Integration:
# Gauss-Hermite without adaptation, as many nodes for a dimension as `rules`
# below says; with fewer the log likelihood of Mplus moves. The designs with
# three nested integrals do not finish within ten minutes at a fine rule, and
# take the coarse one that the test gives fmm()'s likelihood too.
#
# From the package root:
#   Rscript <this file> inputs <folder> [design ...]   the data, and the inputs in <folder>
#   mplus <design>.inp; mplus <design>_mlr.inp         in that folder
#   mplus on every input in the folder of the second pair, which `inputs` writes too
#   Rscript <this file> read <folder>                  the fixture from the outputs
stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "helper-factor-mixture-reference.R"))
source(file.path("tests", "equivalence", "helper-two-level-factor-mixture-extended.R"))
arguments <- commandArgs(trailingOnly = TRUE)
work <- arguments[[2L]]
designs <- tlx_designs()
if (length(arguments) > 2L) designs <- designs[arguments[-(1:2)]]
data_path <- function(name) {
  file.path("tests", "equivalence", "data", "two-level-factor-mixture",
            sprintf("extended-%s.dat", name))
}
tight <- file.path("tests", "equivalence", "fixtures",
                   "two-level-factor-mixture-extended-tight")
# Nodes per dimension: one (the person's factor), two (the clusters' effects)
# or three (all; the same coarse rule in both programs, see tlx_refit()).
rules <- c(none = 0L, person = 50L, clusters = 40L, all = tlx_shared_nodes)
integration <- function(design) {
  gaussian <- all(design$kind == "gaussian")
  if (design$n_group_classes == 1L) {
    if (gaussian) "clusters" else "all"
  } else if (gaussian) "none" else "person"
}

# Every parameter of a design: its name in coef(), the statement that frees it
# in Mplus, the part of the model it belongs to and where Mplus prints it.
# Mplus's last class is the reference, fmm()'s first.
parameter_rows <- function(design) {
  flip <- function(class) 3L - class
  row <- function(name, part, statement, section, parameter, class = NA_character_,
                  scale = "plain") {
    data.frame(name = name, part = part, statement = statement, section = section,
               parameter = toupper(parameter), class = class, scale = scale,
               read = seq_along(part) == 1L)
  }
  do.call(rbind, lapply(names(design$truth), function(name) {
    piece <- strsplit(name, ".", fixed = TRUE)[[1L]]
    number <- function(prefix) {
      found <- grep(prefix, piece, value = TRUE)
      if (length(found) == 1L) flip(as.integer(sub(prefix, "", found)))
    }
    profile <- number("^profile_")
    group <- number("^group_class_")
    last <- piece[[length(piece)]]
    level <- if (length(piece) > 1L) piece[[2L]] else ""
    f <- if (identical(level, "within")) "fw" else "fb"
    switch(piece[[1L]],
      logit = {
        class <- if (is.null(group)) "c#1" else "cb#1"
        predictor <- if (length(piece) == 3L) last
        part <- if (!is.null(group) || identical(predictor, "w")) "between" else "within"
        if (is.null(predictor)) {
          row(name, part, sprintf("[%s*%%s];", class), "Means", class)
        } else row(name, part, sprintf("%s ON %s*%%s;", class, predictor),
                   toupper(paste(class, "ON")), predictor)
      },
      logit_effect = row(name, "between", "c#1*%s;", "Variances", "c#1", scale = "square"),
      loading = row(name, level, sprintf("%s BY %s*%%s;", f, last), toupper(paste(f, "BY")), last),
      factor_regression = row(name, level, sprintf("%s ON %s*%%s;", f, last),
                              toupper(paste(f, "ON")), last),
      factor_mean = row(name, "between c#1", "[fb*%s];", "Means", "fb", "1"),
      factor_sd = row(name, "between", "fb*%s;", "Variances", "fb", scale = "square"),
      log_factor_variance = row(name, "within", "fw*%s;", "Variances", "fw", scale = "exp"),
      log_unique_variance = row(
        name, if (is.null(profile)) "within" else sprintf("within c#%d", profile),
        sprintf("%s*%%s;", last), "Variances", last,
        if (is.null(profile)) NA_character_ else as.character(profile), scale = "exp"), {
          # Thresholds and intercepts.
          ordinal <- grepl("^[0-9]+$", last)
          item <- if (ordinal) piece[[length(piece) - 1L]] else last
          threshold <- piece[[1L]] == "threshold"
          shown <- if (threshold) paste0(item, "$", if (ordinal) last else "1") else item
          # Equal intercepts are stated in both classes under one label.
          part <- if (is.null(profile)) c("between c#1", "between c#2") else if (is.null(group)) {
            sprintf("between c#%d", profile)
          } else sprintf("between cb#%d.c#%d", group, profile)
          class <- if (is.null(profile)) c("1", "2") else if (is.null(group)) {
            as.character(profile)
          } else paste(group, profile)
          label <- if (is.null(profile)) sprintf(" (i%d)", match(item, design$vars)) else ""
          row(name, part, sprintf("[%s*%%s]%s;", shown, label),
              if (threshold) "Thresholds" else "Means", shown, class)
        })
  }))
}

mplus_input <- function(name, design, estimate, robust = FALSE) {
  rows <- parameter_rows(design)
  value <- estimate[rows$name]
  value <- ifelse(rows$scale == "square", value^2, ifelse(rows$scale == "exp", exp(value), value))
  value <- ifelse(rows$scale == "plain", value, pmax(value, 0.05))
  statement <- mapply(sprintf, rows$statement, sprintf("%.2f", value))
  section <- function(part) sprintf("  %s", statement[rows$part == part])
  labels <- sort(setdiff(unique(rows$part), c("within", "between")))
  per_class <- function(level) {
    unlist(lapply(labels[startsWith(labels, level)], function(part) {
      c(sprintf("  %%%s%%", sub("^[a-z]+ ", "", part)), section(part))
    }))
  }
  factor <- design$n_group_classes == 1L
  kinds <- design$kind
  rule <- integration(design)
  used <- unique(c(design$member, design$group, design$within, design$between))
  chosen <- kinds %in% c("binary", "ordinal")
  adjacent <- design$ordinal_model == "adjacent"
  above <- c(if ("w" %in% used) "w", if (!factor) "cb")
  c(sprintf("TITLE: %s;", name), sprintf("DATA: FILE IS %s.dat;", name),
    sprintf("VARIABLE: NAMES ARE cluster x w %s;", paste(design$vars, collapse = " ")),
    sprintf("  USEVARIABLES = %s;", paste(c(used, design$vars), collapse = " ")),
    if (any(chosen)) {
      sprintf("  CATEGORICAL = %s;", paste(ifelse(
        kinds == "ordinal" & adjacent, paste(design$vars, "(gpcm)"), design$vars)[chosen],
        collapse = " "))
    },
    if (any(kinds == "count")) {
      sprintf("  COUNT = %s;", paste(design$vars[kinds == "count"], collapse = " "))
    },
    sprintf("  CLASSES = %sc(2); CLUSTER = cluster;", if (factor) "" else "cb(2) "),
    if ("x" %in% used) "  WITHIN = x;",
    if (length(above) > 0L) sprintf("  BETWEEN = %s;", paste(above, collapse = " ")),
    "ANALYSIS: TYPE = TWOLEVEL MIXTURE; STARTS = 0;",
    if (rule != "none") sprintf(
      "  ALGORITHM = INTEGRATION; INTEGRATION = GAUSSHERMITE(%d); ADAPTIVE = OFF;",
      rules[[rule]]),
    if (robust) "  ESTIMATOR = MLR; PROCESSORS = 1;" else
      "  ESTIMATOR = ML; INFORMATION = OBSERVED; PROCESSORS = 1;",
    "  MCONVERGENCE = 0.000001; CONVERGENCE = 0.0000001;",
    "  LOGCRITERION = 0.000000001; RLOGCRITERION = 0.00000000001;",
    "  MITERATIONS = 5000;",
    "MODEL:", "  %WITHIN%", "  %OVERALL%", sprintf("  fw BY %s@1;", design$vars[[1L]]),
    section("within"), if (factor) per_class("within"),
    "  %BETWEEN%", "  %OVERALL%",
    if (factor) sprintf("  fb BY %s@1;", design$vars[[1L]]),
    section("between"),
    if (factor || all(kinds == "gaussian")) sprintf("  %s@0;", design$vars),
    if (factor) "  [fb@0];",
    per_class("between"),
    # With classes of clusters, the profiles' own variances are in the part of
    # the model that belongs to c alone.
    if (!factor && any(startsWith(labels, "within"))) {
      c("MODEL c:", "  %WITHIN%", per_class("within"))
    },
    "OUTPUT: TECH1 TECH8;")
}

# The printed estimates of one output under the names of coef().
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
  class <- carry("^(?:Latent Class (?:Pattern )?)([0-9]( [0-9])?)$|^Categorical Latent Variables$")
  section <- gsub(" +", " ", carry(paste0(
    "^(Means|Variances|Residual Variances|Intercepts|Thresholds|[A-Z0-9#]+ +(?:BY|ON))$")))
  # A variable regressed on another has an intercept and a residual variance.
  section <- sub("^Residual ", "", sub("^Intercepts$", "Means", section))
  rows <- grep("^[A-Z0-9#$]+( +-?[0-9.]+){4}$", block)
  cells <- do.call(rbind, strsplit(block[rows], " +"))
  printed <- data.frame(class = class[rows], section = section[rows], parameter = cells[, 1L],
                        estimate = as.numeric(cells[, 2L]), se = as.numeric(cells[, 3L]))
  printed <- printed[printed$se > 0, ]
  wanted <- parameter_rows(design)
  wanted <- wanted[wanted$read, ]
  found <- do.call(rbind, lapply(seq_len(nrow(wanted)), function(i) {
    one <- wanted[i, ]
    rows <- which(printed$section == one$section & printed$parameter == one$parameter &
                    (is.na(one$class) | printed$class %in% one$class |
                       printed$class %in% paste(1:2, one$class)))
    # A parameter shared by the classes is printed once per class, and one of
    # a profile once per class of clusters ("1 2" is profile 2 in class 1).
    values <- unique(printed[rows, c("estimate", "se")])
    if (nrow(values) != 1L) {
      stop(sprintf("%s of %s is printed %d times", one$name, basename(path), nrow(values)))
    }
    data.frame(parameter = one$name, scale = one$scale, values)
  }))
  list(log_likelihood = value("^H0 Value"), n_parameters = value("^Number of Free Parameters"),
       n_clusters = value("^Number of clusters"),
       estimator = sub(".* ", "", grep("^Estimator ", lines, value = TRUE)[[1L]]),
       elapsed = sub(".* ", "", grep("Elapsed Time", lines, value = TRUE)[[1L]]), rows = found)
}

# The input with convergence criteria a hundred times smaller, saving its results.
tight_input <- function(input, name) {
  criteria <- c("  MCONVERGENCE = 0.000001; CONVERGENCE = 0.0000001;",
                "  LOGCRITERION = 0.000000001; RLOGCRITERION = 0.00000000001;")
  stopifnot(all(criteria %in% input))
  input[match(criteria, input)] <- c(
    "  MCONVERGENCE = 0.00000001; CONVERGENCE = 0.000000001;",
    "  LOGCRITERION = 0.00000000001; RLOGCRITERION = 0.0000000000001;")
  c(input, sprintf("SAVEDATA: RESULTS = %s_res.dat;", name))
}

# The saved results of a run, under the names of coef(). Mplus saves them
# without labels: each belongs to the parameter whose printed estimate and
# standard error it rounds to.
read_tight <- function(design, name) {
  printed <- read_mplus(design, file.path(tight, paste0(name, ".out")))
  saved <- scan(file.path(tight, paste0(name, "_res.dat")), quiet = TRUE)
  k <- printed$n_parameters
  stopifnot("the file holds the results of this model" = saved[[2 * k + 1]] == k)
  estimate <- saved[seq_len(k)]
  se <- saved[k + seq_len(k)]
  at <- vapply(seq_len(k), function(i) {
    found <- which(abs(estimate - printed$rows$estimate[[i]]) < 5.01e-4 &
                     abs(se - printed$rows$se[[i]]) < 5.01e-4)
    stopifnot("one saved result per printed one" = length(found) == 1L)
    found
  }, integer(1))
  stopifnot("every saved result is used once" = !anyDuplicated(at))
  list(log_likelihood = saved[[2 * k + 2]], estimator = printed$estimator,
       rows = data.frame(parameter = printed$rows$parameter, estimate = estimate[at],
                         se = se[at]))
}

if (identical(arguments[[1L]], "inputs")) {
  fmm <- latents::fmm
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  invisible(lapply(names(designs), function(name) {
    data <- tlx_simulate(designs[[name]])
    utils::write.table(data, data_path(name), quote = FALSE, row.names = FALSE)
    utils::write.table(data, file.path(work, paste0(name, ".dat")), quote = FALSE,
                       row.names = FALSE, col.names = FALSE)
    fit <- tlx_fit(utils::read.table(data_path(name), header = TRUE), designs[[name]],
                   n_starts = 8, seed = 1)
    if (tlx_nested(designs[[name]])) fit <- tlx_refit(fit, tlx_shared_nodes)
    ml <- mplus_input(name, designs[[name]], coef(fit))
    stopifnot("Mplus reads 90 characters of a line" = all(nchar(ml) < 90L))
    writeLines(ml, file.path(work, paste0(name, ".inp")))
    mlr <- mplus_input(name, designs[[name]], coef(fit), robust = TRUE)
    writeLines(mlr, file.path(work, paste0(name, "_mlr.inp")))
    dir.create(tight, showWarnings = FALSE)
    utils::write.table(data, file.path(tight, paste0(name, ".dat")), quote = FALSE,
                       row.names = FALSE, col.names = FALSE)
    writeLines(tight_input(ml, name), file.path(tight, paste0(name, ".inp")))
    writeLines(tight_input(mlr, paste0(name, "_mlr")), file.path(tight, paste0(name, "_mlr.inp")))
    cat(name, as.numeric(logLik(fit)), "\n")
  }))
}

if (identical(arguments[[1L]], "read")) {
  ran <- names(designs)[file.exists(file.path(work, paste0(names(designs), "_mlr.out")))]
  cases <- lapply(stats::setNames(nm = ran), function(name) {
    ml <- read_mplus(designs[[name]], file.path(work, paste0(name, ".out")))
    mlr <- read_mplus(designs[[name]], file.path(work, paste0(name, "_mlr.out")))
    stopifnot("the two runs are ML and MLR" =
                identical(c(ml$estimator, mlr$estimator), c("ML", "MLR")))
    rows <- ml$rows
    rows$se_mlr <- mlr$rows$se
    precise <- lapply(c("", "_mlr"), \(run) read_tight(designs[[name]], paste0(name, run)))
    stopifnot(identical(vapply(precise, `[[`, "", "estimator"), c("ML", "MLR")),
              identical(precise[[1L]]$rows$parameter, rows$parameter),
              identical(precise[[2L]]$rows$parameter, rows$parameter))
    rows$estimate_tight <- precise[[1L]]$rows$estimate
    rows$se_tight <- precise[[1L]]$rows$se
    rows$se_mlr_tight <- precise[[2L]]$rows$se
    list(log_likelihood = ml$log_likelihood, log_likelihood_tight = precise[[1L]]$log_likelihood,
         log_likelihood_mlr = mlr$log_likelihood,
         n_parameters = ml$n_parameters, n_clusters = ml$n_clusters,
         elapsed = c(ml$elapsed, mlr$elapsed), parameters = rows,
         input = readLines(file.path(work, paste0(name, ".inp"))))
  })
  jsonlite::write_json(
    list(provenance = list(
      program = "Mplus", version = "9.1.1",
      generated_by = "tests/equivalence/fixtures/make-two-level-factor-mixture-extended.R",
      generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      data = lapply(data_path(ran), function(path) {
        list(path = path, sha256 = unname(tools::sha256sum(path)))
      }),
      source = paste("full Mplus 9.1.1 (Mac) on data drawn by the generating script; started at",
                     "the estimates of fmm() rounded to two decimals (STARTS = 0); each case",
                     "stores its input")), cases = cases),
    file.path("tests", "equivalence", "fixtures",
              "two-level-factor-mixture-extended-mplus.json"),
    auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
