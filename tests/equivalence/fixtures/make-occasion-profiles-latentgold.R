# Writes fixtures/occasion-profiles-latentgold.json, the Latent GOLD 6.1
# reference of test-lta-occasion-profiles.R: transition models with a
# different number of profiles at each occasion, lta(n_profiles = c(...)),
# on the three designs of equivalence/lta-occasion-profiles (data in
# tests/equivalence/data/occasion-profiles/, written by
# make-occasion-profiles-references.R):
#   a  2 continuous indicators, 3 occasions, profiles 2, 3, 2, n = 600,
#      variances free per profile
#   b  as a with variances equal within an occasion, 15% of the occasions
#      and 5% of the values missing
#   c  5 binary indicators, 2 occasions, profiles 2, 3, n = 1500
#
# Latent GOLD has no dynamic latent variable whose number of states changes,
# so the model is written in wide format as a path model of one nominal
# latent variable per occasion, each regressed on the one before, with the
# indicators of an occasion on that occasion's variable. The syntax and
# data files, the listings and the full-precision write files are kept in
# equivalence/parity-lta/occasion-profiles-latentgold/.
#
# Tables of the fixture:
#   fit         design, log_likelihood, n_parameters (write file, full precision)
#   chain       design, occasion (1 = initial), from, to, probability: the
#               initial probabilities (from NA) and the transition
#               probabilities out of each class, from Latent GOLD's logits
#               against the first class
#   measurement design, occasion, class, indicator, kind (mean, variance,
#               logit), estimate, se: means and variances of continuous
#               indicators (a shared variance has class NA), the logit of the
#               second category of a binary one
#
# Run from the package root, with equivalence/ restored; SLOT names the lock
# script every Latent GOLD run is wrapped in:
#   Rscript tests/equivalence/fixtures/make-occasion-profiles-latentgold.R
work <- file.path("equivalence", "parity-lta", "occasion-profiles-latentgold")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists("equivalence"))
dir.create(work, showWarnings = FALSE, recursive = TRUE)
designs <- list(
  a = list(stub = "y", n_items = 2L, sizes = c(2L, 3L, 2L), type = "continuous",
           variances = "class"),
  b = list(stub = "y", n_items = 2L, sizes = c(2L, 3L, 2L), type = "continuous",
           variances = "equal"),
  c = list(stub = "u", n_items = 5L, sizes = c(2L, 3L), type = "nominal", variances = "none"))
data_path <- function(design) {
  file.path("tests", "equivalence", "data", "occasion-profiles", paste0(design, ".dat"))
}
item_names <- function(design) {
  spec <- designs[[design]]
  lapply(seq_along(spec$sizes), \(t) sprintf("%s%d%d", spec$stub, t, seq_len(spec$n_items)))
}

lg_syntax <- function(design) {
  spec <- designs[[design]]
  items <- item_names(design)
  occasions <- seq_along(spec$sizes)
  classes <- sprintf("C%d", occasions)
  c("//LG6.1//", "version = 6.1", sprintf("infile '%s.dat'", design), "", "model",
    sprintf("title '%s';", design), "options", "   maxthreads=1;", "   algorithm",
    "      tolerance=1e-010 emtolerance=1e-008 emiterations=5000 nriterations=500;",
    "   startvalues", "      seed=20261219 sets=100 tolerance=1e-005 iterations=250;",
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing includeall;", "   output",
    sprintf("      parameters=first standarderrors estimatedvalues=model write='%s_write.txt';",
            design),
    "variables",
    sprintf("   dependent %s;", paste(sprintf("%s %s", unlist(items), spec$type),
                                      collapse = ", ")),
    sprintf("   latent %s;", paste(sprintf("%s nominal %d", classes, spec$sizes),
                                   collapse = ", ")),
    "equations", "   C1 <- 1;",
    sprintf("   %s <- 1 | %s;", classes[-1L], classes[-length(classes)]),
    unlist(lapply(occasions, \(t) sprintf("   %s <- 1 | %s;", items[[t]], classes[t]))),
    unlist(lapply(occasions, \(t) switch(spec$variances,
      class = sprintf("   %s | %s;", items[[t]], classes[t]),
      equal = sprintf("   %s;", items[[t]]), none = NULL))),
    "end model", "")
}

run_latentgold <- function(design) {
  if (file.exists(file.path(work, paste0(design, "_write.txt")))) return(invisible(design))
  wide <- utils::read.table(data_path(design), na.strings = "-99",
                            col.names = unlist(item_names(design)))
  utils::write.table(wide, file.path(work, paste0(design, ".dat")), sep = "\t", quote = FALSE,
                     row.names = FALSE, na = ".", eol = "\r\n")
  writeLines(paste(lg_syntax(design), collapse = "\r\n"), file.path(work, paste0(design, ".lgs")),
             sep = "")
  prefix <- Sys.getenv("WINEPREFIX", file.path(Sys.getenv("HOME"), ".wine-latentgold"))
  wine <- file.path(Sys.getenv("HOME"), "Applications", "Wine Devel.app", "Contents",
                    "Resources", "wine", "bin", "wine")
  folder <- file.path(prefix, "drive_c", "lgparity", paste0("occasion-", design))
  unlink(folder, recursive = TRUE)
  dir.create(folder, recursive = TRUE)
  file.copy(file.path(work, paste0(design, c(".dat", ".lgs"))), folder)
  slot <- Sys.getenv("SLOT")
  # Latent GOLD's exit status is not reliable under Wine; the listing is.
  system(sprintf("cd %s && WINEPREFIX=%s %s %s %s %s.lgs /b /o %s.lst > /dev/null 2>&1",
                 shQuote(folder), shQuote(prefix),
                 if (nzchar(slot)) paste(shQuote(slot), "local 2") else "", shQuote(wine),
                 shQuote("C:\\Program Files\\LatentGOLD6.1\\lg61.exe"), design, design))
  returned <- file.path(folder, paste0(design, c(".lst", "_write.txt")))
  stopifnot("Latent GOLD wrote its listing and write file" = all(file.exists(returned)))
  file.copy(returned, work, overwrite = TRUE)
  invisible(design)
}

returned_lines <- function(file) {
  lines <- readLines(file.path(work, file), warn = FALSE, encoding = "latin1")
  gsub("\r", "", iconv(lines, "latin1", "ASCII", sub = "?"), fixed = TRUE)
}
write_row <- function(lines, name) {
  fields <- strsplit(lines, ",", fixed = TRUE)
  hit <- which(vapply(fields, \(x) length(x) >= 5L && identical(x[5L], name), logical(1L)))
  stopifnot("write file row must occur once" = length(hit) == 1L)
  as.numeric(fields[[hit]][-seq_len(5L)])
}
# The free rows of a block of the listing ("Regression Parameters" or
# "Variances"), in listing order: left side, condition, listed value and error.
listing_block <- function(lines, heading, until) {
  start <- which(startsWith(lines, heading))[1L]
  later <- which(Reduce(`|`, lapply(until, \(text) startsWith(lines, text))))
  end <- later[later > start][1L]
  stopifnot("parameter block not found" = !is.na(start) && !is.na(end))
  rows <- strsplit(lines[seq.int(start + 2L, end - 1L)], "\t", fixed = TRUE)
  rows <- rows[vapply(rows, \(x) length(x) >= 7L && nzchar(x[1L]) && x[1L] != "term",
                      logical(1L))]
  table <- data.frame(lhs = vapply(rows, `[`, "", 1L), condition = vapply(rows, `[`, "", 5L),
                      listed = as.numeric(vapply(rows, `[`, "", 6L)),
                      listed_se = vapply(rows, `[`, "", 7L))
  free <- table[table$listed_se != ".", ]
  free$listed_se <- as.numeric(free$listed_se)
  free
}

parse_design <- function(design) {
  spec <- designs[[design]]
  listing <- returned_lines(paste0(design, ".lst"))
  written <- returned_lines(paste0(design, "_write.txt"))
  regression <- listing_block(listing, "Regression Parameters",
                              c("Variances", "Paired Comparisons"))
  variance <- if (spec$variances == "none") NULL else
    listing_block(listing, "Variances", "Paired Comparisons")
  free <- rbind(regression, variance)
  estimate <- write_row(written, "Parameters")
  error <- write_row(written, "Parameters-SE")
  statistics <- write_row(written, "Statistics")
  n_parameters <- as.numeric(strsplit(
    grep("^Number of parameters", listing, value = TRUE)[1L], "\t")[[1L]][2L])
  stopifnot(
    "the write file and the listing hold the same free parameters" =
      length(estimate) == nrow(free) && nrow(free) == n_parameters,
    "full-precision estimates round to the listed ones" =
      all(abs(estimate - free$listed) < 5.1e-5),
    "full-precision standard errors round to the listed ones" =
      all(abs(error - free$listed_se) < 5.1e-5))
  free$estimate <- estimate
  free$se <- error
  level <- function(text) as.integer(sub(".*\\(([0-9]+)\\)$", "\\1", text))
  name <- function(text) sub("\\([0-9]+\\)$", "", text)
  softmax <- function(logits) exp(c(0, logits)) / sum(exp(c(0, logits)))
  latent <- grepl("^C[0-9]", free$lhs)
  chain <- do.call(rbind, lapply(seq_along(spec$sizes), \(t) {
    rows <- free[latent & name(free$lhs) == sprintf("C%d", t), ]
    if (t == 1L) return(data.frame(design = design, occasion = 1L, from = NA_integer_,
                                   to = seq_len(spec$sizes[1L]),
                                   probability = softmax(rows$estimate)))
    do.call(rbind, lapply(seq_len(spec$sizes[t - 1L]), \(from) {
      data.frame(design = design, occasion = t, from = from, to = seq_len(spec$sizes[t]),
                 probability = softmax(rows$estimate[level(rows$condition) == from]))
    }))
  }))
  item <- free[!latent, ]
  is_variance <- seq_len(nrow(item)) > sum(!grepl("^C[0-9]", regression$lhs))
  indicator <- name(item$lhs)
  measurement <- data.frame(
    design = design, occasion = as.integer(substr(indicator, 2L, 2L)),
    class = ifelse(nzchar(item$condition), level(item$condition), NA_integer_),
    indicator = paste0(spec$stub, substr(indicator, 3L, 3L)),
    kind = if (spec$type == "nominal") "logit" else ifelse(is_variance, "variance", "mean"),
    estimate = item$estimate, se = item$se)
  list(fit = data.frame(design = design, log_likelihood = statistics[1L],
                        n_parameters = n_parameters),
       chain = chain, measurement = measurement)
}

invisible(lapply(names(designs), run_latentgold))
parsed <- lapply(names(designs), parse_design)
bind <- function(part) {
  table <- do.call(rbind, lapply(parsed, `[[`, part))
  row.names(table) <- NULL
  table
}
jsonlite::write_json(
  list(provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-occasion-profiles-latentgold.R",
    generated_at = format(Sys.Date()),
    data = lapply(data_path(names(designs)),
                  \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste(
      "equivalence/parity-lta/occasion-profiles-latentgold/<design>.{lgs,lst} and",
      "<design>_write.txt: Latent GOLD 6.1 Syntax, one nominal latent variable per",
      "occasion in wide format, 100 start sets, tolerance 1e-10, all Bayes constants 0,",
      "missing includeall.")),
    fit = bind("fit"), chain = bind("chain"), measurement = bind("measurement")),
  file.path("tests", "equivalence", "fixtures", "occasion-profiles-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
