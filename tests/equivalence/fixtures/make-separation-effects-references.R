# Writes the stored references of the overlap and categorical effect sizes of
# test-separation.R from the Mplus 9.1.1 outputs and Latent GOLD 6.1
# listings of the kit equivalence/separation-effects (its README: the data,
# the inputs, the tolerances):
#   fixtures/separation-effects-mplus.json
#   fixtures/separation-effects-latentgold.json
#
# Run from the package root, with the kit's returned/ in place:
#   Rscript tests/equivalence/fixtures/make-separation-effects-references.R [output folder]
# The output folder defaults to tests/equivalence/fixtures.

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "latentgold-listing.R"))
kit <- file.path("equivalence", "separation-effects")
returned <- file.path(kit, "returned")
stopifnot("the kit's returned/ is in place" = dir.exists(returned))
arguments <- commandArgs(TRUE)
target <- if (length(arguments)) arguments[[1L]] else file.path("tests", "equivalence", "fixtures")
dir.create(target, showWarnings = FALSE, recursive = TRUE)
generated_by <- "tests/equivalence/fixtures/make-separation-effects-references.R"
cases <- utils::read.csv(file.path("tests", "equivalence", "data", "separation-effects", "cases.csv"),
                         stringsAsFactors = FALSE)
data_path <- function(name) {
  path <- file.path("tests", "equivalence", "data", c("se-identification", "bivariate-residuals"),
                    paste0(name, ".csv"))
  path[file.exists(path)][[1L]]
}
data_record <- function(names) {
  lapply(vapply(names, data_path, character(1)), \(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path(target, name), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
stamp <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")

# --- Mplus -----------------------------------------------------------------
mplus_lines <- function(name) readLines(file.path(returned, sprintf("mplus-es_%s.out", name)), warn = FALSE)
# The lines of the section under an unindented upper-case heading.
mplus_section <- function(lines, heading) {
  start <- which(trimws(lines) == heading & !startsWith(lines, " "))
  stopifnot("the output has the section" = length(start) >= 1L)
  rest <- lines[(start[[1L]] + 1L):length(lines)]
  end <- grep("^[A-Z][A-Z0-9 ,/()'-]+$", rest)
  if (length(end)) rest[seq_len(end[[1L]] - 1L)] else rest
}
# The value carried forward from the last header at or before each line.
carried <- function(is_header, value) {
  at <- which(is_header)
  index <- findInterval(seq_along(is_header), at)
  c(NA_character_, value[at])[index + 1L]
}
# The rows of MODEL RESULTS: class, block (the header over the row), name,
# estimate and standard error.
mplus_results <- function(lines) {
  section <- mplus_section(lines, "MODEL RESULTS")
  row <- "^ +(\\S.*?) +(-?[0-9]+\\.[0-9]+) +(-?[0-9]+\\.[0-9]+) +(-?[0-9.]+|\\*+) +(-?[0-9.]+) *$"
  is_row <- grepl(row, section)
  is_class <- grepl("^Latent Class [0-9]+", section) |
    grepl("^(Categorical Latent Variables|New/Additional Parameters)", section)
  is_block <- !is_row & nzchar(trimws(section)) & !grepl("Estimate +S\\.E\\.|Two-Tailed", section)
  class <- carried(is_class, sub("^Latent Class ([0-9]+).*$", "\\1", section))
  block <- carried(is_block, gsub(" +", " ", trimws(section)))
  data.frame(class = suppressWarnings(as.integer(class[is_row])), block = block[is_row],
             name = sub(row, "\\1", section[is_row]),
             estimate = as.numeric(sub(row, "\\2", section[is_row])),
             se = as.numeric(sub(row, "\\3", section[is_row])), stringsAsFactors = FALSE)
}
mplus_value <- function(lines, label) {
  fields <- strsplit(trimws(lines[grep(label, lines, fixed = TRUE)[[1L]]]), " +")[[1L]]
  as.numeric(fields[length(fields)])
}
mplus <- lapply(cases$case, \(name) {
  lines <- mplus_lines(name)
  stopifnot("the estimation terminated normally" =
              any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines, fixed = TRUE)),
            "the best log likelihood was replicated" =
              !any(grepl("BEST LOGLIKELIHOOD VALUE WAS NOT REPLICATED", lines, fixed = TRUE)))
  rows <- mplus_results(lines)
  new <- grepl("^[A-Z]+[0-9]+(_[0-9]+)?$", rows$name) & is.na(rows$class)
  list(fit = data.frame(case = name, log_likelihood = mplus_value(lines, "H0 Value"),
                        n_parameters = mplus_value(lines, "Number of Free Parameters"), stringsAsFactors = FALSE),
       # The classes' own parameters, by which a class is matched to a profile.
       classes = cbind(case = name, rows[!is.na(rows$class) & rows$block %in% c("Means", "Thresholds"), ],
                       stringsAsFactors = FALSE),
       # The effect sizes; the intermediate quantities (Q*, X*, G*, K*, J*) are left out.
       effects = cbind(case = name, rows[new & grepl("^(O|BC|L|R|P|T)[0-9]", rows$name),
                                         c("name", "estimate", "se")], stringsAsFactors = FALSE))
})
version <- sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
               grep("^Mplus VERSION", mplus_lines(cases$case[[1L]]), value = TRUE)[[1L]])
write_fixture(list(
  fit = do.call(rbind, lapply(mplus, `[[`, "fit")),
  classes = do.call(rbind, lapply(mplus, `[[`, "classes")),
  effects = do.call(rbind, lapply(mplus, `[[`, "effects")),
  provenance = list(
    program = "Mplus", version = version, generated_by = generated_by, generated_at = stamp(),
    data = data_record(unique(cases$data)),
    source = paste("Mplus run on the inputs kit/mplus/es_*.inp of equivalence/separation-effects: TYPE = MIXTURE,",
                   "ESTIMATOR = ML, STARTS = 400 100, labelled means, variances and thresholds; as NEW parameters",
                   "of MODEL CONSTRAINT the overlapping coefficient of each continuous indicator (O), the",
                   "Bhattacharyya coefficient (BC), the log odds ratio (L), the odds ratio in both directions (R),",
                   "the risk difference (P) and the total variation distance (T) of each pair of classes;",
                   "estimates and standard errors as printed (three decimals)"))),
  "separation-effects-mplus.json")

# --- Latent GOLD ----------------------------------------------------------------
# The effect of Class(k) on category m of an indicator, both dummy coded
# with the first as reference: the log odds ratio of category m against the
# first category, class k against class 1.
lg_class_effects <- function(fields) {
  section <- lg_section(fields, "Parameters")
  rows <- Filter(\(row) {
    length(row) >= 5L && grepl("^.+\\([0-9]+\\)$", row[[1L]]) && identical(row[[2L]], "<-") &&
      grepl("^Class\\([0-9]+\\)$", row[[3L]])
  }, section)
  do.call(rbind, lapply(rows, \(row) {
    numbers <- which(is_number(row))
    # A reference cell is printed as 0.0000 with "." for its standard error.
    if (length(numbers) < 2L || identical(row[[numbers[[1L]] + 1L]], ".")) return(NULL)
    data.frame(indicator = sub("\\([0-9]+\\)$", "", row[[1L]]),
               category = as.integer(sub("^.*\\(([0-9]+)\\)$", "\\1", row[[1L]])),
               class = as.integer(gsub("[^0-9]", "", row[[3L]])),
               estimate = as.numeric(row[[numbers[[1L]]]]), se = as.numeric(row[[numbers[[2L]]]]),
               stringsAsFactors = FALSE)
  }))
}
listings <- cases$case[file.exists(file.path(returned, sprintf("latentgold-es_%s.lst", cases$case)))]
latentgold <- lapply(listings, \(name) {
  fields <- lg_fields(file.path(returned, sprintf("latentgold-es_%s.lst", name)))
  stated <- fields[[which(lg_first(fields) == "standard errors")[[1L]]]][[2L]]
  stopifnot("the listing used the observed information" = identical(stated, "standard"))
  list(fit = data.frame(case = name, log_likelihood = lg_number(fields, "Log-likelihood (LL)"),
                        n_parameters = lg_number(fields, "Number of parameters (Npar)"), stringsAsFactors = FALSE),
       profile = cbind(case = name, lg_profile(fields), stringsAsFactors = FALSE),
       effects = cbind(case = name, lg_class_effects(fields), stringsAsFactors = FALSE))
})
write_fixture(list(
  fit = do.call(rbind, lapply(latentgold, `[[`, "fit")),
  profile = do.call(rbind, lapply(latentgold, `[[`, "profile")),
  effects = do.call(rbind, lapply(latentgold, `[[`, "effects")),
  provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generated_by, generated_at = stamp(),
    data = data_record(unique(cases$data[cases$case %in% listings])),
    source = paste("Latent GOLD 6.1 Syntax module under Wine on the syntaxes kit/latentgold/es_*.lgs of",
                   "equivalence/separation-effects: ML (Bayes constants 0), tolerance 1e-12, 100 start sets, each",
                   "categorical indicator regressed on the class with dummy coding (first class and first",
                   "category the references), standarderrors (observed information). Stored as printed (four",
                   "decimals): the effect of each class on each category of each indicator with its standard",
                   "error, and the Profile output"))),
  "separation-effects-latentgold.json")
cat("fixtures written to", target, "\n")
