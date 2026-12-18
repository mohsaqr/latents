# Writes the data and the stored reference of
# test-lta-continuous-time-recovery.R:
#
#   data/continuous-time-lta-recovery-<design>-<seed>.dat   six panels drawn
#       in base R from known parameters by ct_draw_panel() of
#       helper-lta-continuous-time.R (the chain as a jump process, no matrix
#       exponential): designs `gaussian` (2 profiles, 2 Gaussian indicators,
#       400 units of 6 occasions) and `binary` (3 profiles, 4 binary
#       indicators, 600 units of 7 occasions), seeds 501 to 503.
#   fixtures/lta-continuous-time-recovery-latentgold.json   Latent GOLD 6.1
#       Syntax on each panel: a dynamic latent variable with `timeinterval`
#       (the gap to the unit's previous record) and the transition equation
#       in (~tra) coding, whose intercepts are the log intensities. Inputs,
#       listings and full-precision write files are kept in
#       equivalence/parity-lta/continuous-time-latentgold/. Tables:
#         fit          case, log_likelihood, n_parameters
#         initial      case, state, logit (against state 1), se
#         transition   case, from, to, log_intensity, se
#         measurement  case, state, indicator, kind (mean, variance, logit of
#                      category 2), estimate, se
#
# Run from the package root, with equivalence/ restored; SLOT names the lock
# script every Latent GOLD run is wrapped in:
#   Rscript tests/equivalence/fixtures/make-lta-continuous-time-recovery.R
source(file.path("tests", "equivalence", "helper-lta-continuous-time.R"))
work <- file.path("equivalence", "parity-lta", "continuous-time-latentgold")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists("equivalence"))
dir.create(work, showWarnings = FALSE, recursive = TRUE)
cases <- ct_recovery_cases()
data_path <- function(case) {
  file.path("tests", "equivalence", "data", sprintf("continuous-time-lta-recovery-%s.dat", case))
}
panels <- Map(\(design, seed) ct_draw_panel(ct_recovery_designs[[design]], seed),
              cases$design, cases$seed)
names(panels) <- cases$case
invisible(Map(\(panel, case) utils::write.table(panel, data_path(case), row.names = FALSE,
                                                quote = FALSE), panels, cases$case))

lg_syntax <- function(case, design) {
  spec <- ct_recovery_designs[[design]]
  gaussian <- is.null(spec$second)
  items <- if (gaussian) sprintf("y%d", seq_len(ncol(spec$means))) else
    sprintf("u%d", seq_len(ncol(spec$second)))
  c("//LG6.1//", "version = 6.1", sprintf("infile '%s.dat'", case), "", "model",
    sprintf("title '%s';", case), "options", "   maxthreads=1;", "   algorithm",
    "      tolerance=1e-012 emtolerance=1e-010 emiterations=5000 nriterations=500;",
    "   startvalues", "      seed=20261219 sets=50 tolerance=1e-005 iterations=250;",
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing includeall;", "   output",
    sprintf("      parameters=first standarderrors write='%s_write.txt';", case),
    "variables", "   caseid id;", "   timeinterval dtime;",
    sprintf("   dependent %s;", paste(sprintf("%s %s", items,
                                              if (gaussian) "continuous" else "nominal"),
                                      collapse = ", ")),
    "   latent", sprintf("      State nominal dynamic %d;", nrow(spec$intensity)),
    "equations", "   State[=0] <- 1;", "   State <- (~tra) 1 | State[-1];",
    sprintf("   %s <- 1 | State;", items), if (gaussian) sprintf("   %s | State;", items),
    "end model", "")
}

run_latentgold <- function(case, design) {
  if (file.exists(file.path(work, paste0(case, "_write.txt")))) return(invisible(case))
  panel <- panels[[case]]
  # The gap to the unit's previous record; 0 at its first.
  panel$dtime <- stats::ave(panel$time, panel$id, FUN = \(time) c(0, diff(time)))
  utils::write.table(panel, file.path(work, paste0(case, ".dat")), sep = "\t", quote = FALSE,
                     row.names = FALSE, na = ".", eol = "\r\n")
  writeLines(paste(lg_syntax(case, design), collapse = "\r\n"),
             file.path(work, paste0(case, ".lgs")), sep = "")
  prefix <- Sys.getenv("WINEPREFIX", file.path(Sys.getenv("HOME"), ".wine-latentgold"))
  wine <- file.path(Sys.getenv("HOME"), "Applications", "Wine Devel.app", "Contents",
                    "Resources", "wine", "bin", "wine")
  folder <- file.path(prefix, "drive_c", "lgparity", paste0("ct-", case))
  unlink(folder, recursive = TRUE)
  dir.create(folder, recursive = TRUE)
  file.copy(file.path(work, paste0(case, c(".dat", ".lgs"))), folder)
  slot <- Sys.getenv("SLOT")
  # Latent GOLD's exit status is not reliable under Wine; the listing is.
  system(sprintf("cd %s && WINEPREFIX=%s %s %s %s %s.lgs /b /o %s.lst > /dev/null 2>&1",
                 shQuote(folder), shQuote(prefix),
                 if (nzchar(slot)) paste(shQuote(slot), "local 2") else "", shQuote(wine),
                 shQuote("C:\\Program Files\\LatentGOLD6.1\\lg61.exe"), case, case))
  returned <- file.path(folder, paste0(case, c(".lst", "_write.txt")))
  stopifnot("Latent GOLD wrote its listing and write file" = all(file.exists(returned)))
  file.copy(returned, work, overwrite = TRUE)
  invisible(case)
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
# The free rows of a block of the listing, in listing order.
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

parse_case <- function(case, design) {
  gaussian <- is.null(ct_recovery_designs[[design]]$second)
  listing <- returned_lines(paste0(case, ".lst"))
  written <- returned_lines(paste0(case, "_write.txt"))
  regression <- listing_block(listing, "Regression Parameters",
                              c("Variances", "Paired Comparisons"))
  variance <- if (gaussian) listing_block(listing, "Variances", "Paired Comparisons")
  free <- rbind(regression, variance)
  estimate <- write_row(written, "Parameters")
  error <- write_row(written, "Parameters-SE")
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
  free$variance <- seq_len(nrow(free)) > nrow(regression)
  level <- function(text) as.integer(sub(".*\\(([0-9]+)\\)$", "\\1", text))
  name <- function(text) sub("\\([0-9]+\\)$", "", text)
  start <- free[startsWith(free$lhs, "State[=0]"), ]
  move <- free[startsWith(free$lhs, "State("), ]
  item <- free[!startsWith(free$lhs, "State"), ]
  list(fit = data.frame(case = case, log_likelihood = write_row(written, "Statistics")[1L],
                        n_parameters = n_parameters),
       initial = data.frame(case = case, state = level(start$lhs), logit = start$estimate,
                            se = start$se),
       transition = data.frame(case = case, from = level(move$condition), to = level(move$lhs),
                               log_intensity = move$estimate, se = move$se),
       measurement = data.frame(
         case = case, state = level(item$condition), indicator = name(item$lhs),
         kind = if (gaussian) ifelse(item$variance, "variance", "mean") else "logit",
         estimate = item$estimate, se = item$se))
}

invisible(Map(run_latentgold, cases$case, cases$design))
parsed <- Map(parse_case, cases$case, cases$design)
bind <- function(part) {
  table <- do.call(rbind, lapply(parsed, `[[`, part))
  row.names(table) <- NULL
  table
}
jsonlite::write_json(
  list(provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-lta-continuous-time-recovery.R",
    generated_at = format(Sys.Date()),
    data = lapply(data_path(cases$case),
                  \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste(
      "equivalence/parity-lta/continuous-time-latentgold/<case>.{lgs,lst} and",
      "<case>_write.txt: Latent GOLD 6.1 Syntax, timeinterval, (~tra) coding, 50 start",
      "sets, tolerance 1e-12, all Bayes constants 0.")),
    fit = bind("fit"), initial = bind("initial"), transition = bind("transition"),
    measurement = bind("measurement")),
  file.path("tests", "equivalence", "fixtures", "lta-continuous-time-recovery-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
