# Writes fixtures/known-class-methods-mplus.json from Mplus outputs of models
# with KNOWNCLASS, kept in the kit equivalence/p2-known-class-methods (README
# there):
#
#   posted/<case>.out   the outputs of the kit equivalence/mplus-known-class:
#                       User's Guide example 7.21 as statmodel.com posts it
#                       (Mplus 8.8) and two Mplus 9.1.1 Demo runs
#   <case>.out,         the same models run with Mplus 9.1.1 and SAVEDATA:
#   <case>_cprob.dat    SAVE = CPROBABILITIES (ten decimals), when present
#
#   Rscript tests/equivalence/fixtures/make-known-class-methods.R [kit] [output]
#
# Per case: the number of observations, the log likelihood, the parameter
# count, AIC and BIC; every mean, variance and threshold printed for a latent
# class pattern; the estimated pattern proportions; and, for a case with a
# saved file, every record's posterior probabilities of the patterns and its
# most likely class of `c`, in the order of the data file.

arguments <- commandArgs(trailingOnly = TRUE)
kit <- if (length(arguments) >= 1L) arguments[[1L]] else
  file.path("equivalence", "p2-known-class-methods")
output <- if (length(arguments) >= 2L) arguments[[2L]] else
  file.path("tests", "equivalence", "fixtures", "known-class-methods-mplus.json")
cases <- c("ex721", "lpa2m_means", "lca2_measurement")

#' The model results of an Mplus output with KNOWNCLASS as a table
#' @param lines The lines of the output.
#' @return One row per parameter printed for a latent class pattern: `cg`,
#'   `c`, `block`, `parameter`, `estimate`, `standard_error`.
pattern_results <- function(lines) {
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  after <- grep("^[A-Z][A-Z ,]+$", lines)
  block <- lines[(start + 1L):(after[after > start][[1L]] - 1L)]
  pattern <- regmatches(block, regexec("^Latent Class Pattern ([0-9]+) ([0-9]+)$", block))
  # A section of one latent class variable alone (C#k, or CG#h in the layout
  # of a model written in parts) holds what the other variable's classes share.
  single <- regmatches(block, regexec("^Latent Class (CG|C)#([0-9]+)$", block))
  sections <- which(lengths(pattern) > 0L | lengths(single) > 0L |
                      grepl("^Categorical Latent Variables", block))
  blocks <- grep("^ [A-Za-z]", block)
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  stopifnot("every parameter belongs to a section and a block" =
              all(findInterval(rows, sections) > 0L) && all(findInterval(rows, blocks) > 0L))
  section <- sections[findInterval(rows, sections)]
  table <- data.frame(
    cg = vapply(section, \(at) {
      if (length(pattern[[at]])) as.integer(pattern[[at]][[2L]]) else
        if (length(single[[at]]) && single[[at]][[2L]] == "CG") as.integer(single[[at]][[3L]]) else
          NA_integer_
    }, integer(1)),
    c = vapply(section, \(at) {
      if (length(pattern[[at]])) as.integer(pattern[[at]][[3L]]) else
        if (length(single[[at]]) && single[[at]][[2L]] == "C") as.integer(single[[at]][[3L]]) else
          NA_integer_
    }, integer(1)),
    block = trimws(block[blocks[findInterval(rows, blocks)]]),
    parameter = vapply(values[rows], `[[`, character(1), 2L),
    estimate = as.numeric(vapply(values[rows], `[[`, character(1), 3L)),
    standard_error = as.numeric(vapply(values[rows], `[[`, character(1), 4L)),
    stringsAsFactors = FALSE)
  # The rows of a section of one variable alone are repeated for each class
  # of the other.
  across_known <- is.na(table$cg) & !is.na(table$c)
  across_latent <- !is.na(table$cg) & is.na(table$c)
  rbind(table[!is.na(table$cg) & !is.na(table$c), ],
        do.call(rbind, lapply(1:2, \(h) transform(table[across_known, ], cg = h))),
        do.call(rbind, lapply(1:2, \(k) transform(table[across_latent, ], c = k))))
}

#' One case of the kit
#' @param case The stem of the case's files.
#' @return A list with `fit`, `parameters`, `patterns` and `saved`.
read_case <- function(case) {
  own <- file.path(kit, paste0(case, ".out"))
  saved_file <- file.path(kit, paste0(case, "_cprob.dat"))
  has_saved <- file.exists(own) && file.exists(saved_file)
  lines <- sub("\r$", "", readLines(if (has_saved) own else file.path(kit, "posted", paste0(case, ".out"))))
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  number <- function(pattern) {
    as.numeric(sub("^.* ([-0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  header <- grep("^FINAL CLASS COUNTS AND PROPORTIONS FOR THE LATENT CLASS PATTERNS", lines)[[1L]]
  window <- lines[header + seq_len(20L)]
  found <- regmatches(window, regexec("^ +([0-9]+) +([0-9]+) +([0-9.]+) +([0-9.]+)$", window))
  found <- found[lengths(found) > 0L]
  saved <- if (has_saved) {
    # The saved file: its variables are listed under "Order and format of variables".
    order_at <- grep("Order and format of variables", lines)[[1L]]
    format_at <- grep("Save file format", lines)[[1L]]
    listing <- lines[(order_at + 1L):(format_at - 1L)]
    listed <- regmatches(listing, regexec("^ +(\\S+) +[FI][0-9.]+$", listing))
    columns <- vapply(listed[lengths(listed) > 0L], `[[`, character(1), 2L)
    table <- utils::read.table(saved_file, col.names = columns, na.strings = "*")
    list(columns = columns, cprob = unname(as.matrix(table[grep("^CPROB", columns)])),
         cg = table$MLCCG, c = table$MLCC)
  }
  list(
    fit = data.frame(case = case, output = if (has_saved) "Mplus 9.1.1" else version_of(lines),
                     n_observations = number("^Number of observations"),
                     log_likelihood = number("H0 Value"),
                     n_parameters = number("^Number of Free Parameters"),
                     aic = number("Akaike \\(AIC\\)"), bic = number("Bayesian \\(BIC\\)")),
    parameters = cbind(case = case, pattern_results(lines)),
    patterns = data.frame(case = case,
                          cg = as.integer(vapply(found, `[[`, character(1), 2L)),
                          c = as.integer(vapply(found, `[[`, character(1), 3L)),
                          proportion = as.numeric(vapply(found, `[[`, character(1), 5L))),
    saved = saved)
}
#' The Mplus version an output states in its first line
#' @param lines The lines of the output.
#' @return A single string.
version_of <- function(lines) trimws(grep("^Mplus ", lines, value = TRUE)[[1L]])

read <- lapply(stats::setNames(nm = cases), read_case)
hash <- function(file) unname(tools::sha256sum(file.path(kit, file)))
fixture <- list(
  provenance = list(
    program = "Mplus", version = paste(unique(vapply(read, \(case) case$fit$output, character(1))), collapse = "; "),
    generated_by = "tests/equivalence/fixtures/make-known-class-methods.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(
      list(path = "tests/equivalence/data/known-class-ex7.21.dat", sha256 = hash("ex7.21.dat")),
      list(path = "tests/equivalence/data/known-class-lpa2m.dat", sha256 = hash("lpa2m.dat")),
      list(path = "tests/equivalence/data/known-class-lca2.dat", sha256 = hash("lca2.dat"))),
    source = paste("equivalence/p2-known-class-methods: posted/<case>.out (the outputs of the kit",
                   "equivalence/mplus-known-class) or, for a case with saved probabilities, <case>.out",
                   "and <case>_cprob.dat (STARTS = 200 50, LOGCRITERION 1e-10, MCONVERGENCE 1e-8,",
                   "SAVEDATA: SAVE = CPROBABILITIES, FORMAT = F16.10)")),
  fit = do.call(rbind, lapply(read, `[[`, "fit")),
  parameters = do.call(rbind, lapply(read, `[[`, "parameters")),
  patterns = do.call(rbind, lapply(read, `[[`, "patterns")),
  saved = Filter(Negate(is.null), lapply(read, `[[`, "saved")))
rownames(fixture$fit) <- rownames(fixture$parameters) <- rownames(fixture$patterns) <- NULL
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(fixture, output, digits = NA, auto_unbox = TRUE, pretty = FALSE)
