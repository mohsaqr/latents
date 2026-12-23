# Writes the stored references of test-fmm-rotation-mixture.R from the
# factor-rotation-mixture kit (equivalence/factor-rotation-mixture/,
# 2026-12-23; see its README.md), and copies their data files to
# tests/equivalence/data/:
#
#   fixtures/fmm-rotation-mixture-mplus.json      Mplus 9.1.1 Demo, exploratory
#       structural equation models at the eight digits of SAVEDATA: RESULTS:
#       one class with covariates (f1-f2 BY y1-y6 (*1); f1-f2 ON x1 x2; y3 ON
#       x1; mplus/esemx-*.res), one class under a sampling design (TYPE =
#       COMPLEX; mplus/cesem-*.res) and two known groups with loadings equal
#       across them (GROUPING; mplus/mg-*.res)
#   fixtures/fmm-rotation-mixture-mplus-efa.json  Mplus 9.1.1 Demo, TYPE =
#       COMPLEX MIXTURE EFA 2 2 with two classes: the printed output, three
#       decimals (mplus/cmixefa-*.out)
#   fixtures/fmm-rotation-mixture-mplus-ug.json   Mplus User's Guide example
#       5.24 (Mplus 8.8), as posted: an EFA with covariates and direct
#       effects, three decimals (mplus-ug/ex5.24.out)
#   fixtures/fmm-rotation-mixture-latentgold.json Latent GOLD 6.1, `rotation`
#       option: the write= files (latentgold/returned/*_write.txt)
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-rotation-mixture.R

kit <- file.path("equivalence", "factor-rotation-mixture")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/factor-rotation-mixture is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")

copy_data <- function(name) {
  target <- file.path(data_dir, sprintf("fmm-rotation-%s.csv", name))
  stopifnot(file.copy(file.path(kit, "data", paste0(name, ".csv")), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
}
inputs <- sapply(c("cov-one", "cov-two", "svy-one", "svy-two", "clark-two"), copy_data,
                 simplify = FALSE)

stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
provenance <- function(program, version, data, source) {
  list(program = program, version = version,
       generated_by = "tests/equivalence/fixtures/make-fmm-rotation-mixture.R",
       generated_at = stamp, data = unname(data), source = source)
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path(fixture_dir, name), auto_unbox = TRUE,
                       digits = NA, pretty = TRUE, na = "null")
}
factors <- paste0("factor_", seq_len(2L))
row_of <- function(case, quantity, indicator = NA, factor = NA, term = NA, class = NA, values) {
  data.frame(case = case, class = class, quantity = quantity, indicator = indicator,
             factor = factor, term = term, estimate = values[[1L]],
             standard_error = values[[2L]], standardized = values[[3L]],
             standardized_error = values[[4L]], stringsAsFactors = FALSE)
}

# --- Mplus ESEM: RESULTS files -----------------------------------------------
# A RESULTS file holds the estimates, their errors, the STDYX estimates and
# their errors, each in the order of the model's parameters, then the fit.
results_of <- function(case, n_parameters) {
  values <- scan(file.path(kit, "mplus", paste0(case, ".res")), quiet = TRUE)
  stopifnot("four blocks of the model's parameters and the fit" =
              length(values) > 4L * n_parameters + 10L)
  list(blocks = lapply(seq_len(4L), function(block) {
    values[(block - 1L) * n_parameters + seq_len(n_parameters)]
  }), fit = values[-seq_len(4L * n_parameters)])
}
pick <- function(found, at) lapply(found$blocks, `[`, at)
six <- paste0("y", seq_len(6L))

# One class, two factors regressed on x1 and x2, y3 regressed on x1: the
# parameters are those of y1, y2, y4, y5 and y6 (5 intercepts, 10 loadings by
# indicator, 5 residual variances), then the intercept of y3, the four
# regressions of the factors, the loadings of y3, its regression on x1, the
# factor covariance and the residual variance of y3.
plain <- c("y1", "y2", "y4", "y5", "y6")
esemx_direct <- function(case) {
  found <- results_of(case, 30L)
  rbind(
    row_of(case, "loading", rep(plain, each = 2L), rep(factors, times = 5L),
           values = pick(found, 6:15)),
    row_of(case, "loading", "y3", factors, values = pick(found, 26:27)),
    row_of(case, "factor_regression", factor = rep(factors, each = 2L),
           term = rep(c("x1", "x2"), times = 2L), values = pick(found, 22:25)),
    row_of(case, "direct_effect", "y3", term = "x1", values = pick(found, 28L)),
    row_of(case, "factor_correlation", values = pick(found, 29L)),
    row_of(case, "intercept", c(plain, "y3"), values = pick(found, c(1:5, 21L))),
    row_of(case, "unique_variance", c(plain, "y3"), values = pick(found, c(16:20, 30L))),
    row_of(case, "log_likelihood", values = list(found$fit[2L], NA, NA, NA)))
}
# Without the direct effect: 6 intercepts, 12 loadings by indicator, 6
# residual variances, the four regressions and the factor covariance.
esemx_plain <- function(case) {
  found <- results_of(case, 29L)
  rbind(
    row_of(case, "loading", rep(six, each = 2L), rep(factors, times = 6L),
           values = pick(found, 7:18)),
    row_of(case, "factor_regression", factor = rep(factors, each = 2L),
           term = rep(c("x1", "x2"), times = 2L), values = pick(found, 25:28)),
    row_of(case, "factor_correlation", values = pick(found, 29L)),
    row_of(case, "intercept", six, values = pick(found, 1:6)),
    row_of(case, "unique_variance", six, values = pick(found, 19:24)),
    row_of(case, "log_likelihood", values = list(found$fit[2L], NA, NA, NA)))
}
# Under a sampling design, without covariates: 6 intercepts, 12 loadings by
# indicator, 6 residual variances and the factor covariance.
cesem <- function(case) {
  found <- results_of(case, 25L)
  rbind(
    row_of(case, "loading", rep(six, each = 2L), rep(factors, times = 6L),
           values = pick(found, 7:18)),
    row_of(case, "factor_correlation", values = pick(found, 25L)),
    row_of(case, "intercept", six, values = pick(found, 1:6)),
    row_of(case, "unique_variance", six, values = pick(found, 19:24)),
    row_of(case, "log_likelihood", values = list(found$fit[2L], NA, NA, NA)))
}
esem_rows <- rbind(
  do.call(rbind, lapply(c("esemx-geomin", "esemx-geomin-mlr", "esemx-oblimin",
                          "esemx-geomin-orth", "esemx-geomin-cov"), esemx_direct)),
  esemx_plain("esemx-fonly-geomin"),
  do.call(rbind, lapply(c("cesem-strata-w", "cesem-strata-w-fpc", "cesem-strata"), cesem)))

# Two known groups, eight indicators, loadings equal across the groups. With
# equal intercepts: 8 intercepts, 16 loadings by indicator, the residual
# variances and the factor covariance of group A, the residual variances of
# group B, its two factor means, and its factor variance, covariance and
# variance. With intercepts of group B: they follow the factor covariance of
# group A, and group B has no factor means.
eight <- paste0("y", seq_len(8L))
groups <- function(case, scalar) {
  found <- results_of(case, if (scalar) 46L else 52L)
  estimate <- found$blocks[[1L]]
  after <- if (scalar) 33L else 41L
  list(case = case, scalar = scalar,
       # The loadings on the first factor and then on the second.
       loadings = as.vector(matrix(estimate[9:24], 8L, 2L, byrow = TRUE)),
       unique_a = estimate[25:32], covariance_a = estimate[33L],
       unique_b = estimate[after + 1:8],
       means_b = if (scalar) estimate[42:43] else c(0, 0),
       covariance_b = estimate[length(estimate) - 2:0],
       log_likelihood = found$fit[2L])
}
group_cases <- list(
  groups("mg-scalar-geomin", TRUE), groups("mg-scalar-oblimin", TRUE),
  groups("mg-scalar-geomin-orth", TRUE), groups("mg-scalar-geomin-cov", TRUE),
  groups("mg-metric-geomin", FALSE))
write_fixture(list(
  results = esem_rows, groups = group_cases,
  provenance = provenance("Mplus", "9.1.1 Demo",
                          inputs[c("cov-one", "svy-one", "clark-two")], paste(
    "equivalence/factor-rotation-mixture/mplus/esemx-*.inp, cesem-*.inp and",
    "mg-*.inp run by run-all.sh; SAVEDATA: RESULTS, eight significant digits"))),
  "fmm-rotation-mixture-mplus.json")

# --- Mplus COMPLEX MIXTURE EFA output, by class ------------------------------
block_rows <- function(lines, title, label) {
  plain_lines <- trimws(sub(" [(][*] significant at 5% level[)]", "", lines))
  at <- which(plain_lines == title)
  stopifnot("the block is printed once" = length(at) == 1L)
  rest <- lines[seq(at + 1L, length(lines))]
  blank <- which(!nzchar(trimws(rest)))
  first <- grep(label, rest)[1L]
  body <- rest[seq(first, min(blank[blank > first]) - 1L)]
  lapply(strsplit(trimws(gsub("[*]", "", body)), " +"), function(fields) as.numeric(fields[-1L]))
}
unique_block <- function(lines, title) {
  at <- which(trimws(lines) == title)
  unlist(lapply(at, function(index) {
    as.numeric(strsplit(trimws(lines[index + 3L]), " +")[[1L]])
  }))
}
efa_classes <- function(case, rotation) {
  lines <- readLines(file.path(kit, "mplus", paste0(case, ".out")), warn = FALSE)
  two <- grep("^EXPLORATORY FACTOR ANALYSIS WITH 2 FACTOR", lines)[1L]
  lines <- lines[seq(two, length(lines))]
  starts <- grep("MINIMUM ROTATION FUNCTION VALUE", lines)
  ends <- c(starts[-1L] - 1L, length(lines))
  likelihood <- as.numeric(sub(".*H0 Value +", "", grep("H0 Value", lines, value = TRUE)[1L]))
  rows <- do.call(rbind, lapply(seq_along(starts), function(class) {
    chunk <- lines[seq(starts[class], ends[class])]
    matrix_of <- function(title) do.call(rbind, block_rows(chunk, title, "^ +Y[0-9]"))
    loadings <- matrix_of(sprintf("%s ROTATED LOADINGS", rotation))
    errors <- matrix_of(sprintf("S.E. %s ROTATED LOADINGS", rotation))
    correlation <- function(title) {
      block_rows(chunk, title, "^ +[0-9]+ +-?[0-9]*[.][0-9]")[[2L]][1L]
    }
    blank <- list(NA, NA, NA, NA)
    rbind(
      row_of(case, "loading", rep(six, times = 2L), rep(factors, each = 6L), class = class,
             values = list(as.vector(loadings), as.vector(errors), NA, NA)),
      row_of(case, "factor_correlation", class = class, values = list(
        correlation(sprintf("%s FACTOR CORRELATIONS", rotation)),
        correlation(sprintf("S.E. %s FACTOR CORRELATIONS", rotation)), NA, NA)),
      row_of(case, "mean", six, class = class,
             values = list(unique_block(chunk, "ESTIMATED MEANS"), NA, NA, NA)))
  }))
  rbind(rows, row_of(case, "log_likelihood", values = list(likelihood, NA, NA, NA)))
}
efa_cases <- c("cmixefa-geomin" = "GEOMIN", "cmixefa-oblimin" = "OBLIMIN",
               "cmixefa-geomin-strata" = "GEOMIN")
write_fixture(list(
  results = do.call(rbind, unname(Map(efa_classes, names(efa_cases), efa_cases))),
  provenance = provenance("Mplus", "9.1.1 Demo", inputs["svy-two"], paste(
    "equivalence/factor-rotation-mixture/mplus/cmixefa-*.inp run by run-all.sh; the",
    "printed output (MLR, correlation metric), three decimals"))),
  "fmm-rotation-mixture-mplus-efa.json")

# --- Mplus User's Guide example 5.24 -----------------------------------------
# MODEL RESULTS as printed: a header (`F1 BY`, `F1 ON`, `Y1 ON`, `F2 WITH`)
# and under it one row per variable with the estimate and its error.
ug_target <- file.path(data_dir, "fmm-ex5.24.dat")
stopifnot(file.copy(file.path(kit, "mplus-ug", "ex5.24.dat"), ug_target, overwrite = TRUE))
ug_input <- list(path = ug_target, sha256 = unname(tools::sha256sum(ug_target)))
ug_lines <- readLines(file.path(kit, "mplus-ug", "ex5.24.out"), warn = FALSE)
ug_body <- ug_lines[seq(grep("^MODEL RESULTS", ug_lines)[1L],
                        grep("^QUALITY OF NUMERICAL RESULTS", ug_lines)[1L])]
ug_header <- grepl("^ [A-Z0-9]+ +(BY|ON|WITH)$", ug_body)
ug_row <- grepl("^    [A-Z0-9]+ +-?[0-9.]+ +[0-9.]+ ", ug_body)
ug_fields <- strsplit(trimws(ug_body), " +")
ug_table <- data.frame(
  left = vapply(ug_fields[ug_header], `[[`, character(1), 1L)[cumsum(ug_header)[ug_row]],
  kind = vapply(ug_fields[ug_header], `[[`, character(1), 2L)[cumsum(ug_header)[ug_row]],
  right = vapply(ug_fields[ug_row], `[[`, character(1), 1L),
  estimate = as.numeric(vapply(ug_fields[ug_row], `[[`, character(1), 2L)),
  standard_error = as.numeric(vapply(ug_fields[ug_row], `[[`, character(1), 3L)),
  stringsAsFactors = FALSE)
# The rows before the first header of a section without one (intercepts,
# residual variances) follow the last header: only BY, ON and WITH are kept.
ug_table <- ug_table[seq_len(which(ug_table$kind == "WITH")[1L]), ]
ug_name <- function(x) sub("^f", "factor_", tolower(x))
ug_part <- function(rows, quantity, indicator, factor, term) {
  row_of("ex5.24", quantity, indicator, factor, term, class = 1L,
         values = list(rows$estimate, rows$standard_error, NA, NA))
}
ug_by <- ug_table[ug_table$kind == "BY", ]
ug_on <- ug_table[ug_table$kind == "ON", ]
ug_factor_on <- ug_on[startsWith(ug_on$left, "F"), ]
ug_direct <- ug_on[startsWith(ug_on$left, "Y"), ]
ug_with <- ug_table[ug_table$kind == "WITH", ]
stopifnot("sixteen loadings, four regressions, two direct effects, one covariance" =
            identical(c(nrow(ug_by), nrow(ug_factor_on), nrow(ug_direct), nrow(ug_with)),
                      c(16L, 4L, 2L, 1L)))
write_fixture(list(
  results = rbind(
    ug_part(ug_by, "loading", tolower(ug_by$right), ug_name(ug_by$left), NA),
    ug_part(ug_factor_on, "factor_regression", NA, ug_name(ug_factor_on$left),
            tolower(ug_factor_on$right)),
    ug_part(ug_direct, "direct_effect", tolower(ug_direct$left), NA, tolower(ug_direct$right)),
    ug_part(ug_with, "factor_correlation", NA, NA, NA),
    row_of("ex5.24", "log_likelihood", values = list(as.numeric(sub(
      ".*H0 Value +", "", grep("H0 Value", ug_lines, value = TRUE)[1L])), NA, NA, NA)),
    row_of("ex5.24", "n_parameters", values = list(as.numeric(sub(
      ".*Parameters +", "", grep("Number of Free Parameters", ug_lines, value = TRUE)[1L])),
      NA, NA, NA))),
  provenance = provenance("Mplus", "8.8", list(ug_input), paste(
    "Mplus User's Guide example 5.24, input, data and output as posted at",
    "statmodel.com/usersguide/chap5 (equivalence/factor-rotation-mixture/mplus-ug/); ML,",
    "geomin, correlation metric, three decimals"))), "fmm-rotation-mixture-mplus-ug.json")

# --- Latent GOLD -------------------------------------------------------------
written <- function(case, section) {
  lines <- readLines(file.path(kit, "latentgold", "returned", paste0(case, "_write.txt")))
  line <- lines[grepl(sprintf(",%s,", section), lines, fixed = TRUE)][1L]
  as.numeric(strsplit(line, ",", fixed = TRUE)[[1L]][-seq_len(5L)])
}
lg_values <- function(case, at) {
  list(written(case, "Parameters")[at], written(case, "Parameters-SE")[at], NA, NA)
}
lg_likelihood <- function(case) {
  row_of(case, "log_likelihood", values = list(written(case, "Statistics")[1L], NA, NA, NA))
}
lg_size <- function(case, size) {
  stopifnot("the parameter count of the model" = length(written(case, "Parameters")) == size)
}
# The number of parameters the listing reports.
lg_count <- function(case) {
  lines <- readLines(file.path(kit, "latentgold", "returned", paste0(case, ".lst")),
                     warn = FALSE, encoding = "latin1")
  line <- grep("^Number of parameters", lines, value = TRUE, useBytes = TRUE)[1L]
  as.numeric(strsplit(line, "\t", fixed = TRUE)[[1L]][2L])
}
# Loadings on F1 and then on F2, each over the indicators, from `first`.
lg_loadings <- function(case, class, first, indicators) {
  d <- length(indicators)
  row_of(case, "loading", rep(indicators, times = 2L), rep(factors, each = d), class = class,
         values = lg_values(case, first - 1L + seq_len(2L * d)))
}
# One class with covariates: the regressions of F1 and of F2 on x1 and x2, the
# intercepts with the regression of y3 on x1 after the intercept of y3, the
# unique variances, the loadings and the factor covariance.
lg_cov_one <- function(case) {
  lg_size(case, 30L)
  rbind(
    row_of(case, "factor_regression", factor = rep(factors, each = 2L),
           term = rep(c("x1", "x2"), times = 2L), class = 1L, values = lg_values(case, 1:4)),
    row_of(case, "direct_effect", "y3", term = "x1", class = 1L, values = lg_values(case, 8L)),
    lg_loadings(case, 1L, 18L, six),
    row_of(case, "factor_correlation", class = 1L, values = lg_values(case, 30L)),
    lg_likelihood(case))
}
# Two classes of `d` indicators whose loadings differ: `lead` parameters of
# the classes, the intercepts by class within indicator, then per class the
# unique variances, the loadings and the factor covariance.
lg_classes <- function(case, lead, indicators) {
  d <- length(indicators)
  per_class <- 3L * d + 1L
  lg_size(case, lead + 2L * d + 2L * per_class)
  rbind(
    do.call(rbind, lapply(1:2, function(class) {
      start <- lead + 2L * d + (class - 1L) * per_class + d
      rbind(lg_loadings(case, class, start + 1L, indicators),
            row_of(case, "factor_correlation", class = class,
                   values = lg_values(case, start + 2L * d + 1L)),
            row_of(case, "mean", indicators[1L], class = class,
                   values = lg_values(case, lead + class)))
    })),
    lg_likelihood(case))
}
# One class under a design: 6 intercepts, 6 unique variances, the loadings
# and the factor covariance.
lg_svy_one <- function(case) {
  lg_size(case, 25L)
  rbind(lg_loadings(case, 1L, 13L, six),
        row_of(case, "factor_correlation", class = 1L, values = lg_values(case, 25L)),
        lg_likelihood(case))
}
# Loadings equal across two classes, the factor variances of the first class
# fixed at one: `lead` class and factor-mean parameters, the intercepts, the
# unique variances of class 1, the loadings, the factor covariance of class
# 1, the unique variances of class 2 and its factor variance, covariance and
# variance.
lg_shared <- function(case, lead, n_intercepts) {
  base <- lead + n_intercepts + 8L
  lg_size(case, base + 16L + 1L + 8L + 3L)
  rbind(lg_loadings(case, NA, base + 1L, eight),
        row_of(case, "factor_correlation", class = 1L, values = lg_values(case, base + 17L)),
        row_of(case, "factor_covariance", factor = c("factor_1", "factor_1", "factor_2"),
               term = c("factor_1", "factor_2", "factor_2"), class = 2L,
               values = lg_values(case, base + 25L + 1:3)),
        row_of(case, "n_parameters", values = list(lg_count(case), NA, NA, NA)),
        lg_likelihood(case))
}
lg_rows <- rbind(
  lg_cov_one("lg-cov-one-geomin"),
  lg_classes("lg-cov-two-geomin", 2L, six), lg_classes("lg-cov-two-oblimin", 2L, six),
  lg_classes("lg-cov-two-geomin-rob", 2L, six),
  lg_classes("lg-clark-fmm4r-geomin", 1L, eight),
  lg_shared("lg-clark-fmm3r-geomin", 1L, 16L), lg_shared("lg-clark-fmm3r-oblimin", 1L, 16L),
  lg_shared("lg-clark-fmm2r-geomin", 3L, 8L),
  lg_likelihood("lg-clark-fmm2er-geomin-b"),
  lg_svy_one("lg-svy-one-geomin"),
  lg_classes("lg-svy-two-geomin", 1L, six), lg_classes("lg-svy-two-geomin-rob", 1L, six))
write_fixture(list(
  results = lg_rows,
  provenance = provenance("Latent GOLD", "6.1", inputs, paste(
    "equivalence/factor-rotation-mixture/latentgold/*.lgs run under Wine by run.sh;",
    "the write= files, full precision"))), "fmm-rotation-mixture-latentgold.json")
