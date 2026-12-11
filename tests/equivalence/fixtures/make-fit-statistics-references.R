# Writes fixtures/fit-statistics-mplus.json and
# fixtures/fit-statistics-latentgold.json, the stored references of
# test-fit-statistics.R, from the Mplus Demo 9.1.1 outputs and Latent GOLD
# 6.1 listings of equivalence/fit-statistics (its README: the data sets,
# the models, the tolerances), and copies the kit's data to
# tests/equivalence/data/fit-statistics/.
#
# Mplus (returned/m*.out)
#   fit        case, log likelihood, TECH10 chi-squares (likelihood ratio,
#              Pearson) and their df
#   patterns   TECH10 response patterns of m1 and ug7_3: observed, expected,
#              standardized residual, Pearson and log-likelihood contributions
#   entropy    univariate entropy of each indicator (m1, m3, ug7_3, ug7_10)
#   wald       MODEL TEST (joint) and the equality tests of each mean (m3, ug7_10)
#   modindices MODINDICES for WITH within each class: M.I. and E.P.C. (m3, ug7_10)
#   moments    RESIDUAL and TECH7 covariances by class (m3, ug7_10)
# ug7_3 and ug7_10 are User's Guide examples 7.3 and 7.10 rerun on their
# posted data with the fit output added.
# Latent GOLD (returned/lg*.lst)
#   fit        case and model, log likelihood, parameters, df, L-squared,
#              X-squared, Cressie-Read, their p-values, dissimilarity index,
#              bootstrap p of L-squared and its standard error, AIC3 (LL)
#   score      ScoreTest of each restricted association: scope ("shared" for
#              a <-> b, "varying" for a <-> b | Class), score, df, and the
#              EPC(self) of a one-parameter set or of each class
#   wald       Wald(=) of each mean across the classes (vvi model)
#   vuong      the Vuong output of eee against vvi
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-fit-statistics-references.R

kit <- file.path("equivalence", "fit-statistics")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the fit-statistics kit is restored" = dir.exists(file.path(kit, "returned")))
returned <- file.path(kit, "returned")
numbers <- function(line) {
  # Numbers standing alone (not the digit of a name such as Y2).
  pattern <- "(?<![A-Za-z0-9.])-?[0-9]+(\\.[0-9]+)?(e-?[0-9]+)?"
  as.numeric(regmatches(line, gregexpr(pattern, line, perl = TRUE))[[1L]])
}

# --- Mplus ---------------------------------------------------------------
mplus_lines <- function(name) readLines(file.path(returned, paste0(name, ".out")), warn = FALSE)
# The value on the first line matching `label` after line `from`.
mplus_after <- function(lines, from, label) {
  at <- grep(label, lines, fixed = TRUE)
  at <- at[at > from][[1L]]
  value <- numbers(lines[at])
  value[length(value)]
}
mplus_fit <- function(name) {
  lines <- mplus_lines(name)
  chi <- grep("Chi-Square Test of Model Fit for the Binary", lines, fixed = TRUE)
  pearson <- grep("Pearson Chi-Square", lines, fixed = TRUE)
  pearson <- pearson[pearson > chi][[1L]]
  ratio <- grep("Likelihood Ratio Chi-Square", lines, fixed = TRUE)
  ratio <- ratio[ratio > chi][[1L]]
  data.frame(case = name,
             log_likelihood = mplus_after(lines, 0L, "H0 Value"),
             pearson = mplus_after(lines, pearson, "Value"),
             pearson_df = mplus_after(lines, pearson, "Degrees of Freedom"),
             likelihood_ratio = mplus_after(lines, ratio, "Value"),
             likelihood_ratio_df = mplus_after(lines, ratio, "Degrees of Freedom"))
}
mplus_entropy <- function(name) {
  lines <- mplus_lines(name)
  at <- grep("Univariate Entropy", lines, fixed = TRUE)[[1L]]
  data.frame(case = name, indicator = tolower(strsplit(trimws(lines[at + 1L]), " +")[[1L]]),
             entropy = numbers(lines[at + 3L]))
}
mplus_patterns <- function(name) {
  lines <- mplus_lines(name)
  start <- grep("^ +RESPONSE PATTERNS$", lines)[[1L]]
  stop_at <- grep("RESPONSE PATTERN FREQUENCIES AND CHI-SQUARE", lines, fixed = TRUE)[[1L]]
  listing <- unlist(regmatches(lines[start:stop_at],
                               gregexpr("[0-9]+ +[0-9*]+", lines[start:stop_at])))
  key <- do.call(rbind, strsplit(trimws(listing), " +"))
  table_start <- grep("(z-score)", lines, fixed = TRUE)
  table_start <- table_start[table_start > stop_at][[1L]] + 1L
  rows <- lines[table_start:length(lines)]
  rows <- rows[seq_len(which(!grepl("^ +[0-9]+ +[0-9]", rows))[[1L]] - 1L)]
  values <- do.call(rbind, lapply(strsplit(trimws(rows), " +"), as.numeric))
  data.frame(case = name, pattern = key[match(values[, 1L], as.numeric(key[, 1L])), 2L],
             observed = values[, 2L], expected = values[, 3L],
             standardized_residual = values[, 4L], pearson = values[, 5L],
             likelihood_ratio = values[, 6L])
}
mplus_modindices <- function(name) {
  lines <- mplus_lines(name)
  start <- grep("MODEL MODIFICATION INDICES", lines, fixed = TRUE)[[1L]]
  section <- lines[start:length(lines)]
  class_at <- grep("^Latent Class [0-9]+$", section)
  rows <- grep("^[A-Z0-9_]+ +WITH +[A-Z0-9_]+ +-?[0-9]", section)
  do.call(rbind, lapply(rows, function(at) {
    parts <- strsplit(trimws(section[at]), " +")[[1L]]
    data.frame(class = as.integer(sub("Latent Class ", "", section[max(class_at[class_at < at])])),
               indicator_1 = tolower(parts[[3L]]), indicator_2 = tolower(parts[[1L]]),
               mi = as.numeric(parts[[4L]]), epc = as.numeric(parts[[5L]]))
  }))
}
# A lower-triangular Mplus matrix under `heading` in the block of each class.
mplus_triangle <- function(lines, heading, block_label) {
  blocks <- grep(block_label, lines)
  do.call(rbind, lapply(seq_along(blocks), function(k) {
    at <- grep(heading, lines, fixed = TRUE)
    at <- at[at > blocks[[k]]][[1L]]
    vars <- tolower(strsplit(trimws(lines[at + 1L]), " +")[[1L]])
    do.call(rbind, lapply(seq_along(vars), function(i) {
      values <- numbers(lines[at + 2L + i])
      data.frame(class = k, indicator_1 = vars[seq_len(i)], indicator_2 = vars[[i]],
                 value = values)
    }))
  }))
}
# m3's (and ug7_10's) moments, Wald tests and modification indices.
mplus_moments <- function(name) {
  lines <- mplus_lines(name)
  by_class <- "ESTIMATED MODEL AND RESIDUALS .* FOR CLASS"
  residual <- mplus_triangle(lines, "Residuals for Covariances", by_class)
  estimated <- mplus_triangle(lines, "Model Estimated Covariances", by_class)
  tech7 <- mplus_triangle(lines, "Covariances",
                          "SAMPLE STATISTICS WEIGHTED BY ESTIMATED CLASS PROBABILITIES FOR CLASS")
  data.frame(case = name, residual[c("class", "indicator_1", "indicator_2")],
             residual = residual$value, estimated = estimated$value, observed = tech7$value)
}
mplus_wald <- function(name) {
  lines <- mplus_lines(name)
  wald_at <- grep("Wald Test of Parameter Constraints", lines, fixed = TRUE)
  means_at <- grep("EQUALITY TESTS OF MEANS ACROSS THE LATENT CLASSES", lines, fixed = TRUE)
  overall <- grep("Overall test", lines, fixed = TRUE)
  overall <- overall[overall > means_at]
  data.frame(case = name, test = c("joint", tolower(trimws(lines[overall - 1L]))),
             statistic = c(mplus_after(lines, wald_at, "Value"),
                           vapply(overall, function(at) numbers(lines[at])[[1L]], numeric(1))),
             df = c(mplus_after(lines, wald_at, "Degrees of Freedom"), rep(1, length(overall))))
}

# --- Latent GOLD ---------------------------------------------------------
lg_lines <- function(name) {
  iconv(readLines(file.path(returned, paste0(name, ".lst")), warn = FALSE), "latin1", "UTF-8") |>
    sub(pattern = "\r$", replacement = "")
}
# The listing of each model: from its "<title> - LL =" (or "- L\u00b2 =")
# line to the next.
lg_models <- function(lines) {
  starts <- grep(" - (LL|L\u00b2) = ", lines)
  titles <- sub(" - (LL|L\u00b2) = .*$", "", lines[starts])
  titles <- sub("^.*-", "", sub(":Vuong$", "", titles))
  stats::setNames(lapply(seq_along(starts), function(k) {
    lines[starts[[k]]:(if (k < length(starts)) starts[[k + 1L]] - 1L else length(lines))]
  }), titles)
}
lg_field <- function(lines, label, field = 2L) {
  at <- grep(label, lines, fixed = TRUE)
  if (!length(at)) return(NA_real_)
  value <- strsplit(lines[at[[1L]]], "\t", fixed = TRUE)[[1L]][field]
  if (is.na(value) || !nzchar(trimws(value))) NA_real_ else as.numeric(value)
}
lg_fit_row <- function(case, model, lines) {
  data.frame(case = case, model = model,
             log_likelihood = lg_field(lines, "Log-likelihood (LL)"),
             n_parameters = lg_field(lines, "Number of parameters (Npar)"),
             df = lg_field(lines, "Degrees of freedom (df)"),
             likelihood_ratio = lg_field(lines, "L-squared (L"),
             likelihood_ratio_p = lg_field(lines, "L-squared (L", 3L),
             bootstrap_p = lg_field(lines, "L-squared (L", 4L),
             bootstrap_se = lg_field(lines, "L-squared (L", 5L),
             pearson = lg_field(lines, "X-squared"),
             pearson_p = lg_field(lines, "X-squared", 3L),
             cressie_read = lg_field(lines, "Cressie-Read"),
             cressie_read_p = lg_field(lines, "Cressie-Read", 3L),
             dissimilarity = lg_field(lines, "Dissimilarity Index"),
             aic3 = lg_field(lines, "AIC3 (based on LL)"))
}
# Score rows of the "EPC(other) & Score" table, and the EPC(self) of each
# free cell of the restricted association (by class for "| Class").
lg_score_rows <- function(case, model, lines) {
  start <- grep("^EPC\\(other\\) & Score", lines)
  if (!length(start)) return(NULL)
  rows <- lines[(start + 2L):length(lines)]
  rows <- rows[seq_len(which(!grepl("\t<->\t", rows))[[1L]] - 1L)]
  association <- lines[grepl("\t<->\t", lines) & seq_along(lines) < start]
  do.call(rbind, lapply(strsplit(rows, "\t", fixed = TRUE), function(parts) {
    values <- as.numeric(parts[length(parts) - 2:1])
    varying <- identical(parts[[4L]], "|")
    # EPC(self): the term's rows of the association table.
    cells <- association[startsWith(association, paste0(parts[[1L]], "\t")) |
                           startsWith(association, paste0(parts[[1L]], "("))]
    cells <- cells[grepl(paste0("\t", parts[[3L]], "(\\([^)]*\\))?\t"), cells) &
                     xor(!varying, grepl("\t|\tClass(", cells, fixed = TRUE))]
    # The free cells of the restricted association have a standard error
    # of their EPC; the reference cells print ".".
    fields <- strsplit(cells, "\t", fixed = TRUE)
    free <- vapply(fields, function(cell) !identical(cell[[11L]], "."), logical(1))
    epc <- vapply(fields[free], function(cell) as.numeric(cell[[10L]]), numeric(1))
    data.frame(case = case, model = model, indicator_1 = parts[[1L]], indicator_2 = parts[[3L]],
               scope = if (varying) "varying" else "shared", score = values[[1L]],
               df = values[[2L]],
               epc = if (length(epc)) toString(format(epc, digits = 15)) else NA_character_)
  }))
}
lg_cases <- c("lg01", "lg01m", "lg02", "lg02s", "lg03", "lg03b")
lg_all <- lapply(lg_cases, function(case) lg_models(lg_lines(case)))
names(lg_all) <- lg_cases
lg_fit <- do.call(rbind, unlist(lapply(lg_cases, function(case) {
  Map(function(model, lines) lg_fit_row(case, model, lines), names(lg_all[[case]]), lg_all[[case]])
}), recursive = FALSE))
lg_score <- do.call(rbind, unlist(lapply(lg_cases, function(case) {
  Map(function(model, lines) lg_score_rows(case, model, lines), names(lg_all[[case]]), lg_all[[case]])
}), recursive = FALSE))
vvi <- lg_all$lg03$vvi
paired <- which(startsWith(vvi, "y") &
                  grepl("\t<-\t1\t|\tClass\tClass\t1\t2\t", vvi, fixed = TRUE))
lg_wald <- do.call(rbind, lapply(strsplit(vvi[paired], "\t", fixed = TRUE), function(parts) {
  data.frame(test = parts[[1L]], statistic = as.numeric(parts[[9L]]), df = as.numeric(parts[[10L]]))
}))
eee <- lg_all$lg03$eee
lg_vuong <- data.frame(
  model = "eee", reference = "vvi",
  reference_log_likelihood = lg_field(eee, "LL of H0 model"),
  vlmr_mean = lg_field(eee, "Mean of VLMR Distr."),
  vlmr_sd = lg_field(eee, "StdDev of VLMR Distr."),
  likelihood_ratio = lg_field(eee, "-2LL Diff (VLMR)"),
  likelihood_ratio_p = lg_field(eee, "-2LL Diff (VLMR)", 3L),
  omega2 = lg_field(eee, "Variance LL Diff"),
  omega2_p = lg_field(eee, "Variance LL Diff", 3L),
  z = lg_field(eee, "Z-Value Mean LL Diff"),
  z_p = lg_field(eee, "Z-Value Mean LL Diff", 3L))

# --- write ---------------------------------------------------------------
target_dir <- file.path("tests", "equivalence", "data", "fit-statistics")
dir.create(target_dir, showWarnings = FALSE, recursive = TRUE)
data_names <- c("f1", "f1m", "f2", "f2s", "f3")
stopifnot(file.copy(file.path(kit, "kit", paste0(data_names, ".csv")),
                    file.path(target_dir, paste0(data_names, ".csv")), overwrite = TRUE))
# The User's Guide data, as posted (whitespace-separated, no header).
ug_names <- c("ex7.3", "ex7.10")
stopifnot(file.copy(file.path(kit, "kit", paste0(ug_names, "-mplus.dat")),
                    file.path(target_dir, paste0(ug_names, ".dat")), overwrite = TRUE))
targets <- c(file.path(target_dir, paste0(data_names, ".csv")),
             file.path(target_dir, paste0(ug_names, ".dat")))
data_provenance <- lapply(targets, \(target) list(path = target, sha256 = unname(tools::sha256sum(target))))
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
generator <- "tests/equivalence/fixtures/make-fit-statistics-references.R"
jsonlite::write_json(
  list(fit = rbind(mplus_fit("m1"), mplus_fit("m1m"), mplus_fit("m2"), mplus_fit("ug7_3")),
       patterns = rbind(mplus_patterns("m1"), mplus_patterns("ug7_3")),
       entropy = rbind(mplus_entropy("m1"), mplus_entropy("m3"), mplus_entropy("ug7_3"),
                       mplus_entropy("ug7_10")),
       wald = rbind(mplus_wald("m3"), mplus_wald("ug7_10")),
       modindices = rbind(data.frame(case = "m3", mplus_modindices("m3")),
                          data.frame(case = "ug7_10", mplus_modindices("ug7_10"))),
       moments = rbind(mplus_moments("m3"), mplus_moments("ug7_10")),
       provenance = list(
         program = "Mplus", version = "Demo 9.1.1", generated_by = generator,
         generated_at = stamp, data = data_provenance,
         source = paste("equivalence/fit-statistics, Mplus Demo 9.1.1, ESTIMATOR = ML,",
                        "100 or 200 random starts; returned/m1.out (f1), m1m.out (f1m),",
                        "m2.out (f2), m3.out (f3), and User's Guide examples 7.3 and 7.10",
                        "on their posted data (ug7_3.out, ug7_10.out)"))),
  file.path("tests", "equivalence", "fixtures", "fit-statistics-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(
  list(fit = lg_fit, score = lg_score, wald = lg_wald, vuong = lg_vuong,
       provenance = list(
         program = "Latent GOLD", version = "6.1", generated_by = generator,
         generated_at = stamp, data = data_provenance,
         source = paste("equivalence/fit-statistics, Latent GOLD 6.1 Syntax module under",
                        "Wine: pure ML (Bayes constants 0), tolerance 1e-12, 50 start sets;",
                        "returned/lg01.lst (f1), lg01m.lst (f1m), lg02.lst (f2),",
                        "lg02s.lst (f2s), lg03.lst and lg03b.lst (f3)"))),
  file.path("tests", "equivalence", "fixtures", "fit-statistics-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
cat("fixtures written\n")
