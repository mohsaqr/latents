# Mplus fixtures: shared helpers. Sourced by make-kit.R and compare.R.
#
# A fixture case is one file in cases/ that calls mplus_fixture(). It holds
# everything both programs need: the seeded data, the Mplus inputs (one or
# more models), the latents fits of the same models and the comparison of
# the two. Adding a model to the kit is adding one case file.

#' Define a fixture case
#'
#' @param id Lower-case name, letters, digits and `-`; file names start with it.
#' @param title One line on what the case checks.
#' @param covers The latents functions and options the case anchors.
#' @param demo Whether the case fits the Mplus Demo's limits (at most six
#'   dependent and two independent variables); the others need full Mplus.
#' @param data A function of no arguments returning the data frame (seeded).
#' @param models A named list of functions; each takes `names`, the column
#'   names in the order the data file holds them, and returns the Mplus input
#'   lines after the DATA command (see mplus_input()).
#' @param fit A function of the data returning a named list of latents fits,
#'   one per model name (or any objects `compare` needs).
#' @param compare A function of `outputs` (a named list of
#'   MplusAutomation::readModels() results, one per model), `fits` and
#'   `data`, returning compare_rows() rows.
#' @return A list of class `mplus_fixture`.
mplus_fixture <- function(id, title, covers, demo, data, models, fit, compare) {
  stopifnot(
    "`id` must be lower-case letters, digits and `-`" =
      is.character(id) && length(id) == 1L && grepl("^[a-z0-9-]+$", id),
    "`title` must be one string" = is.character(title) && length(title) == 1L,
    "`covers` must name what is checked" = is.character(covers) && length(covers) > 0L,
    "`demo` must be TRUE or FALSE" = isTRUE(demo) || isFALSE(demo),
    "`data`, `fit` and `compare` must be functions" =
      is.function(data) && is.function(fit) && is.function(compare),
    "`models` must be a named list of functions" =
      is.list(models) && length(models) > 0L && !is.null(names(models)) &&
      all(grepl("^[a-z0-9]+$", names(models))) && all(vapply(models, is.function, logical(1)))
  )
  structure(list(id = id, title = title, covers = covers, demo = demo, data = data,
                 models = models, fit = fit, compare = compare), class = "mplus_fixture")
}

#' Every case in cases/, in file order
#' @param root The mplus-fixtures folder.
#' @return A named list of `mplus_fixture` objects.
load_fixtures <- function(root) {
  files <- sort(list.files(file.path(root, "cases"), "[.]R$", full.names = TRUE))
  # A file defines `case`, or `cases`, a list: a full-size case with its
  # Demo-sized twin, sharing one comparison, so the comparison is checked on
  # real Mplus output before the full case goes to someone with full Mplus.
  cases <- do.call(c, lapply(files, \(file) {
    env <- new.env(parent = globalenv())
    sys.source(file, env)
    found <- if (!is.null(env$cases)) env$cases else list(env$case)
    stopifnot("each case file defines `case` or `cases`" =
                length(found) > 0L && all(vapply(found, inherits, logical(1), "mplus_fixture")))
    found
  }))
  ids <- vapply(cases, `[[`, "", "id")
  stopifnot("case ids are unique" = !anyDuplicated(ids))
  stats::setNames(cases, ids)
}

#' Evaluate an expression under a fixed seed, leaving the caller's RNG alone
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  expr
}

#' Mplus input lines after the DATA command
#'
#' Every input asks for STARTS large enough that Mplus reaches the global
#' maximum, and saves TECH1 so parameter numbering is on record.
#' @param title Title line.
#' @param names Variables in the data file, in order.
#' @param use Variables to analyse.
#' @param variable Extra VARIABLE lines (CLUSTER, CLASSES, CATEGORICAL, ...).
#' @param analysis ANALYSIS lines.
#' @param model MODEL lines.
#' @param output OUTPUT options.
#' @param savedata Extra SAVEDATA lines, or character().
#' @return Character lines.
mplus_input <- function(title, names, use, variable, analysis, model,
                        output = "TECH1", savedata = character()) {
  wrap <- function(words, lead) {
    # Mplus reads at most 90 characters a line.
    lines <- Reduce(\(acc, word) {
      last <- acc[length(acc)]
      if (nchar(last) + nchar(word) + 1L > 80L) return(c(acc, paste("     ", word)))
      acc[length(acc)] <- paste(last, word)
      acc
    }, words, lead)
    lines[length(lines)] <- paste0(lines[length(lines)], ";")
    lines
  }
  c(sprintf("TITLE: %s;", title),
    "VARIABLE:", wrap(names, "    NAMES ="), wrap(use, "    USEVARIABLES ="),
    paste0("    ", variable),
    "ANALYSIS:", paste0("    ", analysis),
    "MODEL:", paste0("    ", model),
    sprintf("OUTPUT: %s;", output),
    if (length(savedata)) c("SAVEDATA:", paste0("    ", savedata)))
}

#' Read one Mplus output
read_mplus <- function(file) {
  stopifnot("the Mplus output exists" = file.exists(file))
  # Only the sections the cases use. MplusAutomation 1.3's reader of the
  # BCH/DU3STEP/DE3STEP tables (lcCondMeans) aborts on these outputs, and its
  # class-count reader fails once that is skipped; cases read the auxiliary
  # tables from `output`, the output's text.
  output <- withCallingHandlers(
    MplusAutomation::readModels(file, what = c("summaries", "parameters", "tech1", "tech3", "output"),
                                quiet = TRUE),
    # Its parser of RESULTS IN PROBABILITY SCALE (five columns)
    # warns on a column count; case 02 reads that table itself.
    warning = \(w) if (grepl("NAs introduced by coercion|not a multiple of vector length",
                             conditionMessage(w)))
      invokeRestart("muffleWarning"))
  # MplusAutomation 1.4 returns "Parameters in the Overall Part of the Model"
  # with LatentClass "Overall"; 1.3 leaves that part out, and the cases are
  # written for 1.3 (they read the part from the text, mplus_overall_part()).
  # Its rows are dropped so both versions give one table.
  table <- output$parameters$unstandardized
  if (is.data.frame(table) && "LatentClass" %in% names(table)) {
    output$parameters$unstandardized <- table[as.character(table$LatentClass) != "Overall", , drop = FALSE]
  }
  output
}

#' Comparison rows at the precision Mplus prints
#'
#' @param quantity What is compared.
#' @param mplus,latents The two values (same length as `quantity`).
#' @param decimals Decimals Mplus prints; the tolerance is half a unit of the
#'   last printed place, plus `extra` for rounding carried through arithmetic.
#' @param extra Additional tolerance.
#' @param basis "printed" or a short word on why the tolerance is wider.
#' @return A data frame: quantity, mplus, latents, difference, tolerance,
#'   basis, status.
compare_rows <- function(quantity, mplus, latents, decimals, extra = 0, basis = "printed") {
  stopifnot(length(quantity) == length(mplus), length(mplus) == length(latents))
  tolerance <- 0.5 * 10^(-decimals) + extra + 1e-12
  difference <- abs(as.numeric(mplus) - as.numeric(latents))
  data.frame(quantity = quantity, mplus = as.numeric(mplus), latents = as.numeric(latents),
             difference = difference, tolerance = tolerance, basis = basis,
             status = ifelse(is.finite(difference) & difference <= tolerance, "agree", "disagree"))
}

#' Mplus's printed fit summary of one output
mplus_summary <- function(output) {
  s <- output$summaries
  c(log_likelihood = s$LL, parameters = s$Parameters,
    scaling = s$LLCorrectionFactor %||% NA_real_)
}

#' Unstandardized means and variances of the indicators by class
#' @return Data frame: class (Mplus's numbering), parameter, term, est, se.
mplus_class_moments <- function(output, indicators) {
  p <- output$parameters$unstandardized
  p <- p[p$paramHeader %in% c("Means", "Variances", "Intercepts", "Residual.Variances") &
           tolower(p$param) %in% tolower(indicators), ]
  data.frame(class = as.integer(p$LatentClass),
             parameter = ifelse(p$paramHeader %in% c("Means", "Intercepts"), "mean", "variance"),
             term = tolower(p$param), est = p$est, se = p$se)
}

#' Pair classes of the two programs by the mean of one indicator
#' @param mplus_means,latents_means Named by class, the key indicator's means.
#' @return Named integer: for each Mplus class (names), the latents class.
pair_classes <- function(mplus_means, latents_means) {
  stopifnot(length(mplus_means) == length(latents_means))
  ours <- names(latents_means)[order(latents_means)]
  stats::setNames(as.integer(ours), names(mplus_means)[order(mplus_means)])
}

# Readers of output sections MplusAutomation does not give (moved from the
# LTA and regression cases).

# Mplus's TECH3 covariance of the estimates, both triangles filled.
mplus_tech3 <- function(output) {
  covariance <- output$tech3$paramCov
  stopifnot("TECH3 was printed" = is.matrix(covariance))
  covariance[upper.tri(covariance)] <- t(covariance)[upper.tri(covariance)]
  covariance
}

# The TECH1 numbers of the latent class regression slopes, BETA(C), which
# MplusAutomation does not parse: a matrix, rows the regressed classes
# ("C2#1"), columns the predicting ones ("C1#1"); 0 where not estimated.
# Mplus prints one BETA(C) block per regressed variable and at most five
# columns a block; the blocks are read into one matrix.
mplus_tech1_beta <- function(lines) {
  start <- grep("PARAMETER SPECIFICATION FOR LATENT CLASS REGRESSION MODEL PART", lines)[1]
  stopifnot("TECH1 was printed" = !is.na(start))
  rest <- lines[(start + 1L):length(lines)]
  rest <- rest[seq_len(grep("STARTING VALUES", rest)[1] - 1L)]
  headings <- grep("^ +[A-Z]+\\(C\\)$", rest)
  blocks <- lapply(seq_along(headings), \(b) {
    last <- if (b < length(headings)) headings[b + 1L] - 1L else length(rest)
    if (!identical(trimws(rest[headings[b]]), "BETA(C)")) return(NULL)
    block <- trimws(rest[(headings[b] + 1L):last])
    block <- block[nzchar(block) & !grepl("^_", block)]
    # A header line holds class names only; a row starts with one and has numbers.
    is_header <- grepl("^C[0-9]+#[0-9]+( +C[0-9]+#[0-9]+)*$", block)
    pieces <- lapply(split(block, cumsum(is_header)), \(piece) {
      columns <- strsplit(piece[1], " +")[[1]]
      cells <- strsplit(piece[-1], " +")
      data.frame(row = rep(vapply(cells, `[`, "", 1L), each = length(columns)),
                 column = columns,
                 number = as.numeric(unlist(lapply(cells, `[`, -1L))))
    })
    do.call(rbind, pieces)
  })
  entries <- do.call(rbind, blocks)
  stopifnot("TECH1 has BETA(C)" = !is.null(entries))
  beta <- matrix(0, length(unique(entries$row)), length(unique(entries$column)),
                 dimnames = list(unique(entries$row), unique(entries$column)))
  beta[cbind(entries$row, entries$column)] <- entries$number
  beta
}

# The "Parameters in the Overall Part of the Model" block of MODEL RESULTS,
# which MplusAutomation leaves out: paramHeader, param, est, se and
# LatentClass "all". No rows when the model has no such block.
mplus_overall_part <- function(lines) {
  start <- grep("^Parameters in the Overall Part of the Model", lines)[1]
  empty <- data.frame(paramHeader = character(), param = character(), est = numeric(),
                      se = numeric(), LatentClass = character())
  if (is.na(start)) return(empty)
  end <- grep("^Parameters for Class-specific Model Parts", lines)
  block <- lines[(start + 1L):(end[end > start][1] - 1L)]
  # A heading is one space in ("Variances"); a value line four, with the
  # estimate, S.E., Est./S.E. and p-value.
  heading <- cumsum(grepl("^ [A-Z]", block))
  values <- grepl("^    [A-Z]", block)
  if (!any(values)) return(empty)
  headings <- trimws(block[grepl("^ [A-Z]", block)])
  cells <- strsplit(trimws(block[values]), " +")
  data.frame(paramHeader = headings[heading[values]],
             param = vapply(cells, `[`, "", 1L),
             est = as.numeric(vapply(cells, `[`, "", 2L)),
             se = as.numeric(vapply(cells, `[`, "", 3L)),
             LatentClass = "all")
}

# The class proportions "BASED ON THE ESTIMATED MODEL", read from the output
# text: MplusAutomation 1.3 cannot read the class counts of Mplus 9.1.1 (it
# compares as.numeric("9.1.1") with 7.3 and fails). Returns class, proportion.
mplus_model_proportions <- function(lines) {
  start <- grep("^FINAL CLASS COUNTS AND PROPORTIONS FOR THE LATENT CLASSES$", lines)
  start <- start[lines[start + 1L] == "BASED ON THE ESTIMATED MODEL"][1]
  stopifnot("the output has the model-estimated class proportions" = !is.na(start))
  block <- lines[(start + 2L):length(lines)]
  block <- block[seq_len(match(TRUE, grepl("^[A-Z]", block)) - 1L)]
  cells <- strsplit(trimws(grep("^ +[0-9]+ +[0-9.]+ +[0-9.]+$", block, value = TRUE)), " +")
  data.frame(class = as.integer(vapply(cells, `[`, "", 1L)),
             proportion = as.numeric(vapply(cells, `[`, "", 3L)))
}
