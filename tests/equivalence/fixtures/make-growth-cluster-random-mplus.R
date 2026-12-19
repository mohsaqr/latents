# Writes fixtures/growth-cluster-random-mplus.json, the Mplus reference of
# test-growth-cluster-random.R, and the three datasets it is fitted to
# (tests/equivalence/data/growth-cluster-random-{a,b,c}.csv). The data are
# drawn here in base R from the model
#
#   y_ijt = b0_k + b1_k t + a_ij + s_ij t + u_j + e_ijt
#
# (person i of cluster j in class k; a, s the person's random intercept and
# slope, u the cluster's random intercept, common to the classes), the Mplus
# inputs are written and run here (TYPE = TWOLEVEL MIXTURE, the form of User's
# Guide example 10.8 without the between-level covariate and without cluster
# variation in the class logits), and the printed results are read.
#
#   a  2 classes, 40 clusters of 8, random intercept, variances equal
#   b  2 classes, 30 clusters of 10, random intercept and slope (one
#      covariance matrix), one residual variance
#   c  3 classes, 50 clusters of 4 to 8, random intercept and residual
#      variance of each class
#
# ESTIMATOR = ML: standard errors from the observed information, as latents
# reports them (the default of TYPE = TWOLEVEL MIXTURE is MLR, a sandwich).
# Every number is as Mplus prints it (three decimals). `parameters` has one
# row per printed estimate with a standard error: run, level, block, section,
# name, estimate, se.
#
# Run from the package root, Mplus at /Applications/Mplus/mplus:
#   Rscript tests/equivalence/fixtures/make-growth-cluster-random-mplus.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
stopifnot("Mplus is installed" = file.exists(mplus))
data_dir <- file.path("tests", "equivalence", "data")
work <- file.path(tempdir(), "growth-cluster-random-mplus")
dir.create(work, showWarnings = FALSE)

draw <- function(seed, sizes, intercepts, slopes, shares, random_sd, slope_sd,
                 residual_sd, cluster_sd, times = 0:3) {
  set.seed(seed)
  school <- rep(seq_along(sizes), sizes)
  n <- length(school)
  class <- sample(seq_along(shares), n, replace = TRUE, prob = shares)
  level <- intercepts[class] + stats::rnorm(n, 0, random_sd[class]) +
    stats::rnorm(length(sizes), 0, cluster_sd)[school]
  slope <- slopes[class] + stats::rnorm(n, 0, slope_sd)
  outcomes <- vapply(times, \(t) level + slope * t + stats::rnorm(n, 0, residual_sd[class]),
                     numeric(n))
  colnames(outcomes) <- sprintf("y%d", times + 1L)
  data.frame(person = seq_len(n), school = school, outcomes)
}
set.seed(1612)
sizes_c <- sample(4:8, 50L, replace = TRUE)
wide <- list(
  a = draw(1603, rep(8L, 40L), c(0, 4), c(1, -0.5), c(0.55, 0.45), sqrt(c(0.4, 0.4)), 0,
           sqrt(c(0.5, 0.5)), sqrt(0.8)),
  b = draw(1611, rep(10L, 30L), c(1, 5), c(0.8, -0.4), c(0.4, 0.6), sqrt(c(0.5, 0.5)),
           sqrt(0.1), sqrt(c(0.4, 0.4)), sqrt(0.6)),
  c = draw(1612, sizes_c, c(0, 4, 8), c(1, -0.5, 0), c(0.4, 0.35, 0.25),
           sqrt(c(0.3, 0.6, 0.4)), 0, sqrt(c(0.4, 0.7, 0.5)), sqrt(0.5)))

long <- function(data) {
  out <- stats::reshape(data, direction = "long", varying = sprintf("y%d", 1:4), v.names = "y",
                        timevar = "time", times = 0:3, idvar = "person")
  out <- out[order(out$person, out$time), c("person", "school", "time", "y")]
  rownames(out) <- NULL
  out
}
targets <- vapply(names(wide), \(name) {
  target <- file.path(data_dir, sprintf("growth-cluster-random-%s.csv", name))
  utils::write.csv(long(wide[[name]]), target, row.names = FALSE)
  utils::write.table(wide[[name]], file.path(work, sprintf("gcr%s.dat", name)),
                     row.names = FALSE, col.names = FALSE)
  target
}, character(1))

head_lines <- function(name, classes) c(
  sprintf("TITLE: two-level growth mixture %s, form of UG ex10.8;", name),
  sprintf("DATA: FILE = gcr%s.dat;", name),
  "VARIABLE: NAMES = person school y1-y4;",
  "  USEVARIABLES = y1-y4;",
  sprintf("  CLASSES = c (%d);", classes),
  "  CLUSTER = school;",
  "ANALYSIS: TYPE = TWOLEVEL MIXTURE;",
  "  ESTIMATOR = ML;",
  "  ALGORITHM = INTEGRATION;",
  "  INTEGRATION = 30;",
  "  PROCESSORS = 1;",
  "  LOGCRITERION = 0.00000001;",
  "  RLOGCRITERION = 0.0000000001;",
  "  MCONVERGENCE = 0.000001;",
  "  MITERATIONS = 5000;",
  "  STARTS = 80 20;",
  "MODEL:",
  "  %WITHIN%",
  "  %OVERALL%",
  "  iw sw | y1@0 y2@1 y3@2 y4@3;")
between_lines <- function(classes) c(
  "  %BETWEEN%",
  "  %OVERALL%",
  "  ib sb | y1@0 y2@1 y3@2 y4@3;",
  "  y1-y4@0;",
  "  sb@0;",
  sprintf("  c#%d@0;", seq_len(classes - 1L)),
  unlist(lapply(seq_len(classes), \(k) c(sprintf("  %%c#%d%%", k), "  [ib sb];"))),
  "OUTPUT: TECH1;")
inputs <- list(
  a = c(head_lines("a", 2L), "  y1-y4 (rv);", "  sw@0;", between_lines(2L)),
  b = c(head_lines("b", 2L), "  y1-y4 (rv);", "  iw WITH sw;", between_lines(2L)),
  c = c(head_lines("c", 3L), "  sw@0;",
        unlist(lapply(1:3, \(k) c(sprintf("  %%c#%d%%", k), sprintf("  y1-y4 (r%d);", k), "  iw;"))),
        between_lines(3L)))

run <- function(name) {
  stopifnot("Mplus input lines are under 90 characters" = all(nchar(inputs[[name]]) < 90L))
  writeLines(inputs[[name]], file.path(work, sprintf("gcr%s.inp", name)))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  status <- system2(mplus, sprintf("gcr%s.inp", name), stdout = FALSE)
  stopifnot("Mplus ran" = status == 0L)
  readLines(sprintf("gcr%s.out", name))
}
outputs <- lapply(stats::setNames(nm = names(inputs)), run)

read_fit <- function(name) {
  lines <- outputs[[name]]
  value <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  stopifnot("the best log likelihood was replicated" =
              any(grepl("BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)),
            "the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  data.frame(run = name, log_likelihood = value("H0 Value"),
             n_parameters = value("Number of Free Parameters"),
             bic = value("Bayesian \\(BIC\\)"),
             version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                           grep("^Mplus VERSION", lines, value = TRUE)[[1L]]))
}
read_results <- function(name) {
  lines <- outputs[[name]]
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]]
  body <- lines[seq(from + 1L, to - 1L)]
  body <- body[nzchar(trimws(body))]
  numeric_row <- grepl("^\\s+\\S+\\s+-?[0-9.]+\\s+[0-9.]+\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", body)
  level_row <- grepl("^(Within|Between) Level", body)
  block_row <- grepl("^(Latent Class|Categorical Latent)", body)
  header_row <- !numeric_row & !block_row & !level_row & !grepl("Two-Tailed|Estimate", body)
  # Each estimate belongs to the last level, block and section heading above it.
  last <- function(is_heading) {
    c(NA_character_, trimws(body[is_heading]))[cumsum(is_heading) + 1L]
  }
  fields <- strsplit(trimws(body[numeric_row]), "\\s+")
  rows <- data.frame(run = name, level = last(level_row)[numeric_row],
                     block = last(block_row)[numeric_row],
                     section = gsub("\\s+", " ", last(header_row | block_row)[numeric_row]),
                     name = vapply(fields, `[[`, character(1), 1L),
                     estimate = as.numeric(vapply(fields, `[[`, character(1), 2L)),
                     se = as.numeric(vapply(fields, `[[`, character(1), 3L)))
  # Fixed loadings and fixed zeros are not estimates.
  rows[rows$se > 0, , drop = FALSE]
}
fit <- do.call(rbind, lapply(names(inputs), read_fit))
stopifnot("one Mplus version" = length(unique(fit$version)) == 1L)
parameters <- do.call(rbind, lapply(names(inputs), read_results))
rownames(parameters) <- NULL

content <- list(
  fit = fit[c("run", "log_likelihood", "n_parameters", "bic")],
  parameters = parameters,
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Mplus", version = fit$version[[1L]],
    generated_by = "tests/equivalence/fixtures/make-growth-cluster-random-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Mplus", fit$version[[1L]], "(full), TYPE = TWOLEVEL MIXTURE, ESTIMATOR = ML,",
                   "ALGORITHM = INTEGRATION with 30 points, STARTS = 80 20; inputs in `inputs`, written",
                   "and run by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-cluster-random-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
