# Writes the stored reference of test-fmm-rotation-categorical.R from the kit
# fmm-rotation-categorical (equivalence/fmm-rotation-categorical/, 2026-12-24),
# and copies the kit's Mplus inputs and outputs and its data files beside it:
#
#   fixtures/fmm-rotation-categorical/*.inp, *.out   Mplus 9.1.1, TYPE = MIXTURE
#       EFA 2 2 with CATEGORICAL indicators, ESTIMATOR = MLR, ALGORITHM =
#       INTEGRATION with 40 Gauss-Hermite points a factor and ADAPTIVE = OFF.
#       Mplus's default, 15 adaptive points, is kept in adaptive/ of the kit:
#       in the two-class model it ends at a log likelihood of -25939.926 or
#       -25940.028 by the start, where the fixed rule gives -25939.980. The
#       two-class runs start from the seed of the best of 60 random starts
#       (two-search.out of the kit)
#   fixtures/fmm-rotation-categorical/mplus.json     the printed output of each
#       run: the log likelihood, the number of parameters and, by class, the
#       rotation criterion, the rotated loadings and factor correlations in
#       the correlation metric with their MLR standard errors (three
#       decimals) and the class proportions
#   data/fmm-rotation-categorical-*.csv              the data (make-data.R of
#       the kit, seeds 20261224 to 20261227)
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-rotation-categorical.R

kit <- file.path("equivalence", "fmm-rotation-categorical")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/fmm-rotation-categorical is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures", "fmm-rotation-categorical")
data_dir <- file.path("tests", "equivalence", "data")
dir.create(fixture_dir, showWarnings = FALSE)

# Each run: its data, its rotation as Mplus titles it, and its classes.
cases <- list(
  "one-geomin" = list(data = "rc-one", rotation = "GEOMIN", classes = 1L),
  "one-oblimin" = list(data = "rc-one", rotation = "OBLIMIN", classes = 1L),
  # Mplus refuses VARIMAX for categorical indicators by maximum likelihood;
  # the orthogonal Crawford-Ferguson varimax is the same criterion.
  "one-varimax" = list(data = "rc-one", rotation = "CF-VARIMAX", classes = 1L),
  "ord-geomin" = list(data = "rc-ord", rotation = "GEOMIN", classes = 1L),
  "ord-oblimin" = list(data = "rc-ord", rotation = "OBLIMIN", classes = 1L),
  "two-geomin" = list(data = "rc-two", rotation = "GEOMIN", classes = 2L),
  "two-oblimin" = list(data = "rc-two", rotation = "OBLIMIN", classes = 2L))

copy_data <- function(name) {
  target <- file.path(data_dir, sprintf("fmm-rotation-categorical-%s.csv", sub("^rc-", "", name)))
  stopifnot(file.copy(file.path(kit, "data", paste0(name, ".csv")), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
}
inputs <- lapply(unique(vapply(cases, `[[`, character(1), "data")), copy_data)
for (case in names(cases)) {  # the runs as they were made
  for (extension in c(".inp", ".out")) {
    stopifnot(file.copy(file.path(kit, "mplus", paste0(case, extension)),
                        file.path(fixture_dir, paste0(case, extension)), overwrite = TRUE))
  }
}

# A printed matrix: the rows from the first that `label` matches to the next
# blank line, without their row names and significance stars.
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
number_after <- function(lines, text) {
  as.numeric(sub(sprintf(".*%s +", text), "", grep(text, lines, value = TRUE)[1L]))
}
factors <- paste0("factor_", 1:2)
row_of <- function(case, quantity, class = NA, indicator = NA, factor = NA, estimate,
                   standard_error = NA) {
  data.frame(case = case, class = class, quantity = quantity, indicator = indicator,
             factor = factor, estimate = estimate, standard_error = standard_error,
             stringsAsFactors = FALSE)
}
read_case <- function(case) {
  setting <- cases[[case]]
  lines <- readLines(file.path(kit, "mplus", paste0(case, ".out")), warn = FALSE)
  stopifnot("the run ended normally" = !any(grepl("NOT TERMINATE NORMALLY|[*]{3} ERROR", lines)))
  fit <- lines[seq(grep("^MODEL FIT INFORMATION", lines)[1L], length(lines))]
  # A class's results follow its rotation criterion.
  starts <- grep("MINIMUM ROTATION FUNCTION VALUE", fit)
  stopifnot("one rotation a class" = length(starts) == setting$classes)
  ends <- c(starts[-1L] - 1L, length(fit))
  proportions <- if (setting$classes == 1L) 1 else {
    at <- grep("BASED ON THE ESTIMATED MODEL", fit)[1L]
    rows <- grep("^ +[0-9]+ +[0-9.]+ +[0-9.]+$", fit[seq(at, at + 12L)], value = TRUE)
    vapply(strsplit(trimws(rows), " +"), function(fields) as.numeric(fields[3L]), numeric(1))
  }
  by_class <- do.call(rbind, lapply(seq_along(starts), function(class) {
    chunk <- fit[seq(starts[class], ends[class])]
    matrix_of <- function(title) do.call(rbind, block_rows(chunk, title, "^ +U[0-9]"))
    loadings <- matrix_of(sprintf("%s ROTATED LOADINGS", setting$rotation))
    errors <- matrix_of(sprintf("S.E. %s ROTATED LOADINGS", setting$rotation))
    indicators <- paste0("u", seq_len(nrow(loadings)))
    correlation <- function(title) {
      block_rows(chunk, title, "^ +[0-9]+ +-?[0-9]*[.][0-9]")[[2L]][1L]
    }
    # An orthogonal rotation prints no factor correlations.
    oblique <- any(trimws(sub(" [(][*].*$", "", chunk)) ==
                     sprintf("%s FACTOR CORRELATIONS", setting$rotation))
    rbind(
      row_of(case, "loading", class, rep(indicators, times = 2L),
             rep(factors, each = length(indicators)), as.vector(loadings), as.vector(errors)),
      if (oblique) row_of(
        case, "factor_correlation", class,
        estimate = correlation(sprintf("%s FACTOR CORRELATIONS", setting$rotation)),
        standard_error = correlation(sprintf("S.E. %s FACTOR CORRELATIONS",
                                             setting$rotation))),
      row_of(case, "proportion", class, estimate = proportions[class]),
      row_of(case, "criterion", class,
             estimate = number_after(chunk, "MINIMUM ROTATION FUNCTION VALUE")))
  }))
  rbind(by_class,
        row_of(case, "log_likelihood", estimate = number_after(fit, "H0 Value")),
        row_of(case, "n_parameters", estimate = number_after(fit, "Number of Free Parameters")))
}

jsonlite::write_json(
  list(results = do.call(rbind, lapply(names(cases), read_case)),
       provenance = list(
         program = "Mplus", version = "9.1.1",
         generated_by = "tests/equivalence/fixtures/make-fmm-rotation-categorical.R",
         generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
         source = paste(
           "equivalence/fmm-rotation-categorical/mplus/*.inp, one Mplus job at a time (copied to",
           "tests/equivalence/fixtures/fmm-rotation-categorical/); the printed output of",
           "TYPE = MIXTURE EFA 2 2 (MLR, 40 Gauss-Hermite points a factor, not adaptive;",
           "correlation metric), three decimals"))),
  file.path(fixture_dir, "mplus.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE,
  na = "null")
