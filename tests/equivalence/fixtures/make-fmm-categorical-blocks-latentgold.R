# Writes fixtures/fmm-categorical-blocks-latentgold.json from the kit
# equivalence/lca-level2/latentgold/ (gitignored; the verification material
# of ledger row LCA-18).
#
# Latent GOLD 6.1 (Wine), Syntax module, on one row per subject and block
# (the long data of the Mplus comparison, a block with no response left
# out): the subject is the group (`groupid`), its class the group-level
# class GClass, the subject factor the group-level continuous factor GF, the
# block factor the case-level continuous factor F, their loadings equated by
# a shared label, the items' intercepts and their slopes on block dummies by
# GClass (so that a threshold differs by block and class). Free loadings:
# the variance of GF is one and that of F free; Rasch: loadings one and both
# variances free. Bayes constants zero, `quadrature nodes=30` for each
# factor, 20 start sets of 50 iterations, tolerance 1e-10. The kit's
# latentgold/make-inputs.R writes the syntax and data, latentgold/run-all.sh
# runs them under Wine.
#
# Stored for each case: the log likelihood and the estimates with full
# digits (the file Latent GOLD writes), the number of parameters, and on
# fmm()'s scale the estimates (a threshold of block 1 is minus the item's
# intercept, of another block minus the sum of the intercept and the block's
# slope; the log of a variance) with the standard errors of those that are
# parameters of Latent GOLD's model or a function of one (the logit, the
# thresholds of block 1, the loadings, the log variances by the delta
# method). The written parameters are checked against the listing's rounded
# ones before they are used.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-categorical-blocks-latentgold.R
kit <- file.path("equivalence", "lca-level2", "latentgold")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's Latent GOLD runs are present" =
            file.exists(file.path(kit, "simulated_missing", "simulated_missing_write.txt")))
cases <- list(
  simulated_free = list(data = "a", size = 3L, n_blocks = 3L, rasch = FALSE),
  simulated_constant = list(data = "b", size = 2L, n_blocks = 4L, rasch = TRUE),
  simulated_missing = list(data = "c", size = 3L, n_blocks = 3L, rasch = FALSE))
data_path <- function(case) {
  file.path("tests", "equivalence", "data",
            sprintf("fmm-categorical-blocks-simulated-%s.dat", case$data))
}
read_case <- function(name) {
  case <- cases[[name]]
  folder <- file.path(kit, name)
  fields <- strsplit(readLines(file.path(folder, paste0(name, "_write.txt")), warn = FALSE),
                     ",", fixed = TRUE)
  row <- function(label) {
    found <- Filter(\(entry) length(entry) > 5L && identical(entry[[5L]], label), fields)
    stopifnot("one row of that name in the written file" = length(found) == 1L)
    as.numeric(found[[1L]][-(1:5)])
  }
  parameters <- row("Parameters")
  errors <- row("Parameters-SE")
  variances <- row("(Co)variancesLatent")
  variance_errors <- row("(Co)variancesLatent-SE")
  listing <- iconv(readLines(file.path(folder, paste0(name, ".lst")), warn = FALSE),
                   "latin1", "UTF-8")
  n_parameters <- as.numeric(sub(".*\\s", "", trimws(grep("Number of parameters", listing,
                                                          value = TRUE)[[1L]])))
  # The order of the written parameters: the Cholesky terms of the free
  # variances, the class logit, then for each item its intercept in each
  # class, its slope on each block dummy in each class and (free loadings)
  # its loading, once.
  n_variances <- if (case$rasch) 2L else 1L
  per_item <- 2L * case$n_blocks + if (case$rasch) 0L else 1L
  stopifnot("the written parameters are those of the model" =
              length(parameters) == n_parameters &&
              n_parameters == n_variances + 1L + case$size * per_item)
  # The listing's regression rows in the same order: the rows with a
  # standard error, the loading on F (equated with that on GF) left out.
  first <- grep("^Regression Parameters", listing)[[1L]]
  last <- grep("^Variances", listing)[[1L]]
  rows <- strsplit(listing[seq(first + 2L, last - 1L)], "\t", fixed = TRUE)
  rows <- Filter(\(entry) length(entry) >= 7L && "<-" %in% entry, rows)
  numbers <- lapply(rows, \(entry) {
    values <- entry[nzchar(trimws(entry))]
    arrow <- match("<-", values)
    bar <- match("|", values)
    after <- if (is.na(bar)) arrow + 1L else bar + 1L
    list(term = values[arrow + 1L], coef = values[after + 1L], error = values[after + 2L])
  })
  kept <- Filter(\(entry) !identical(entry$error, ".") && !identical(entry$term, "F"), numbers)
  printed <- vapply(kept, \(entry) as.numeric(entry$coef), numeric(1))
  regression <- parameters[-seq_len(n_variances)]
  stopifnot("the written parameters are the listing's, in its order" =
              length(printed) == length(regression) &&
              max(abs(printed - regression)) < 5.1e-5)
  items <- names(utils::read.table(data_path(case), header = TRUE, nrows = 1L))
  position <- \(item, offset) n_variances + 1L + (item - 1L) * per_item + offset
  logit <- n_variances + 1L
  thresholds <- do.call(c, lapply(seq_len(case$n_blocks), \(block) {
    do.call(c, lapply(seq_len(case$size), \(item) {
      do.call(c, lapply(1:2, \(class) {
        base <- position(item, class)
        slope <- if (block > 1L) position(item, 2L * (block - 1L) + class)
        name <- sprintf("threshold.profile_%d.%s.1", class, items[(block - 1L) * case$size + item])
        list(stats::setNames(list(list(
          estimate = -(parameters[base] + if (is.null(slope)) 0 else parameters[slope]),
          standard_error = if (is.null(slope)) errors[base] else NA_real_)), name))
      }))
    }))
  }))
  thresholds <- do.call(c, thresholds)
  loadings <- if (!case$rasch) {
    at <- vapply(seq_len(case$size), \(item) position(item, per_item), numeric(1))
    # The factor's sign is free: fmm() reports loadings that sum to a
    # positive number.
    turn <- sign(sum(parameters[at]))
    stats::setNames(lapply(at, \(index) {
      list(estimate = turn * parameters[index], standard_error = errors[index])
    }), sprintf("loading.shared.%s", items[seq_len(case$size)]))
  }
  log_variance <- \(index) list(estimate = log(variances[index]),
                                standard_error = variance_errors[index] / variances[index])
  stopifnot("the variance of GF is one with free loadings" = case$rasch || variances[1L] == 1)
  entries <- c(
    list(logit.profile_2 = list(estimate = parameters[logit], standard_error = errors[logit])),
    thresholds, loadings,
    if (case$rasch) list(log_factor_variance.shared = log_variance(1L)),
    list(log_block_variance.shared = log_variance(2L)))
  estimated <- vapply(entries, `[[`, numeric(1), "estimate")
  with_error <- Filter(\(entry) !is.na(entry$standard_error), entries)
  list(log_likelihood = row("Statistics")[[1L]], n_parameters = n_parameters,
       n_groups = as.numeric(sub(".*\\s", "", trimws(grep("Number of groups", listing,
                                                           value = TRUE)[[1L]]))),
       nodes = as.numeric(sub(".*\\s", "", trimws(grep("^nodes", listing, value = TRUE)[[1L]]))),
       seconds = as.numeric(readLines(file.path(folder, "seconds.txt"))),
       estimates = as.list(estimated),
       standard_errors = lapply(with_error, `[[`, "standard_error"),
       input = readLines(file.path(folder, paste0(name, ".lgs"))))
}
paths <- vapply(cases, data_path, character(1))
jsonlite::write_json(list(
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-fmm-categorical-blocks-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(paths), \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Latent GOLD 6.1 under Wine on the long layout of each data set (one row per",
                   "subject and block); equivalence/lca-level2/latentgold/<case>/<case>.lgs, .lst",
                   "and _write.txt; each case stores its syntax in `input`")),
  cases = lapply(stats::setNames(nm = names(cases)), read_case)),
  file.path("tests", "equivalence", "fixtures", "fmm-categorical-blocks-latentgold.json"),
  digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null")
