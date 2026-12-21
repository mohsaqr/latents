# Writes the stored references of test-standard-error-variants.R,
# test-identification.R and test-separation.R from the Latent GOLD 6.1
# listings and Mplus 9.1.1 outputs of the kit equivalence/se-identification
# (its README: the data, the inputs, the tolerances):
#   fixtures/standard-error-variants-latentgold.json
#   fixtures/identification-latentgold.json
#   fixtures/identification-mplus.json
#   fixtures/separation-mplus.json
# The data are those of tests/equivalence/data/se-identification/ (written by
# the kit's make-kit.R). Mplus 9.1.1 has no expected information and no
# jackknife for TYPE = MIXTURE (kit README), so the standard-error variants
# have no Mplus fixture.
#
# Run from the package root, with the kit's returned/ in place:
#   Rscript tests/equivalence/fixtures/make-se-identification-references.R [output folder]
# The output folder defaults to tests/equivalence/fixtures.

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "latentgold-listing.R"))
kit <- file.path("equivalence", "se-identification")
returned <- file.path(kit, "returned")
stopifnot("the kit's returned/ is in place" = dir.exists(returned))
arguments <- commandArgs(TRUE)
target <- if (length(arguments)) arguments[[1L]] else file.path("tests", "equivalence", "fixtures")
dir.create(target, showWarnings = FALSE, recursive = TRUE)
generated_by <- "tests/equivalence/fixtures/make-se-identification-references.R"
data_folder <- file.path("tests", "equivalence", "data", "se-identification")
data_record <- function(names) {
  lapply(file.path(data_folder, paste0(names, ".csv")),
         \(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path(target, name), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
stamp <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
# --- Mplus -----------------------------------------------------------------
mplus_lines <- function(name) readLines(file.path(returned, sprintf("mplus-%s.out", name)), warn = FALSE)
mplus_has <- function(name) file.exists(file.path(returned, sprintf("mplus-%s.out", name)))
# The lines of the section under an unindented upper-case heading.
mplus_section <- function(lines, heading) {
  start <- which(trimws(lines) == heading & !startsWith(lines, " "))
  if (!length(start)) return(character())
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
# The rows of a results section: class, block (the header over the row),
# name, estimate and standard error.
mplus_results <- function(lines, heading) {
  section <- mplus_section(lines, heading)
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
  at <- grep(label, lines, fixed = TRUE)
  if (!length(at)) return(NA_real_)
  fields <- strsplit(trimws(lines[at[[1L]]]), " +")[[1L]]
  as.numeric(fields[length(fields)])
}
mplus_fit <- function(name) {
  lines <- mplus_lines(name)
  data.frame(case = name, log_likelihood = mplus_value(lines, "H0 Value"),
             n_parameters = mplus_value(lines, "Number of Free Parameters"),
             terminated_normally = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines, fixed = TRUE)),
             not_identified = any(grepl("NON-IDENTIFIED|MAY NOT BE IDENTIFIED|NOT IDENTIFIED", lines)),
             errors_not_computed = any(grepl("STANDARD ERRORS .* COULD NOT BE COMPUTED|MAY NOT BE\\s+TRUSTWORTHY",
                                             paste(lines, collapse = " "))),
             stringsAsFactors = FALSE)
}
mplus_table <- function(names, heading) {
  names <- names[vapply(names, mplus_has, logical(1))]
  do.call(rbind, lapply(names, \(name) {
    rows <- mplus_results(mplus_lines(name), heading)
    if (nrow(rows)) data.frame(case = name, rows, stringsAsFactors = FALSE)
  }))
}

mplus_version <- function(name) {
  sub("^Mplus VERSION ([0-9.]+).*$", "\\1", grep("^Mplus VERSION", mplus_lines(name), value = TRUE)[[1L]])
}

# Separation: the profile models with the effect sizes as NEW parameters.
separation_cases <- c("sep_faithful_vvv", "sep_iris_vvi", "sep_diabetes_vvi", "sep_iris_eei")
separation_cases <- separation_cases[vapply(separation_cases, mplus_has, logical(1))]
stopifnot("the separation outputs are in returned/" = length(separation_cases) == 4L)
write_fixture(list(
  fit = do.call(rbind, lapply(separation_cases, mplus_fit)),
  parameters = mplus_table(separation_cases, "MODEL RESULTS"),
  provenance = list(
    program = "Mplus", version = mplus_version(separation_cases[[1L]]), generated_by = generated_by,
    generated_at = stamp(), data = data_record(c("faithful", "iris", "diabetes")),
    source = paste("Mplus run on the inputs kit/mplus/sep_*.inp of equivalence/se-identification: TYPE = MIXTURE,",
                   "ESTIMATOR = ML, STARTS = 200 50, labelled means and variances, the standardised mean",
                   "differences and Mahalanobis distances as NEW parameters of MODEL CONSTRAINT; estimates and",
                   "standard errors as printed (three decimals)"))),
  "separation-mplus.json")

# Identification: what Mplus says of the two- and three-class models of the
# Stouffer-Toby items.
identification_cases <- c("ident_values_2", "ident_values_3", "ident_values3_3")
identification_cases <- identification_cases[vapply(identification_cases, \(name) {
  mplus_has(name) && any(grepl("H0 Value", mplus_lines(name), fixed = TRUE))
}, logical(1))]
if (length(identification_cases) == 3L) {
  write_fixture(list(
    fit = do.call(rbind, lapply(identification_cases, \(name) {
      lines <- mplus_lines(name)
      # "THE FOLLOWING PARAMETERS WERE FIXED:" is followed by one line per
      # parameter Mplus fixed "to avoid singularity of the information matrix".
      fixed_at <- grep("THE FOLLOWING PARAMETERS WERE FIXED", lines, fixed = TRUE)
      fixed <- if (length(fixed_at)) {
        rest <- lines[-seq_len(fixed_at[[1L]])]
        sum(cumprod(grepl("^ +Parameter [0-9]+,", rest)))
      } else 0L
      cbind(mplus_fit(name)[c("case", "log_likelihood", "n_parameters")], n_fixed = fixed,
            condition_number = mplus_value(lines, "Condition Number for the Information Matrix"))
    })),
    provenance = list(
      program = "Mplus", version = mplus_version(identification_cases[[1L]]), generated_by = generated_by,
      generated_at = stamp(), data = data_record("values"),
      source = paste("Mplus run on the inputs kit/mplus/ident_values*.inp of equivalence/se-identification:",
                     "TYPE = MIXTURE, ESTIMATOR = ML, STARTS = 200 50; the log likelihood, the number of free",
                     "parameters, the condition number of the information matrix and the number of parameters",
                     "listed under ONE OR MORE PARAMETERS WERE FIXED TO AVOID SINGULARITY OF THE INFORMATION",
                     "MATRIX (THE SINGULARITY IS MOST LIKELY BECAUSE THE MODEL IS NOT IDENTIFIED)"))),
    "identification-mplus.json")
} else message("identification-mplus.json not written: the ident_values outputs are missing or stopped")

# --- Latent GOLD ----------------------------------------------------------------
lg_path <- function(name) file.path(returned, sprintf("latentgold-%s.lst", name))
variants <- c(std = "standard", exp = "expected", jk = "jackknife", np = "npbootstrap")
listings <- sub("^latentgold-(.*)\\.lst$", "\\1", list.files(returned, "^latentgold-(std|exp|jk|np)_.*\\.lst$"))
errors <- lapply(listings, \(name) {
  fields <- lg_fields(lg_path(name))
  variant <- sub("_.*$", "", name)
  case <- sub("^[a-z]+_", "", name)
  stated <- fields[[which(lg_first(fields) == "standard errors")[[1L]]]][[2L]]
  stopifnot("the listing used the requested standard errors" = identical(stated, variants[[variant]]))
  continuous <- any(lg_first(lg_section(fields, "Parameters")) == "Variances")
  list(fit = data.frame(case = case, variant = variants[[variant]],
                        log_likelihood = lg_number(fields, "Log-likelihood (LL)"),
                        n_parameters = lg_number(fields, "Number of parameters (Npar)"),
                        n = lg_number(fields, "Number of cases"), stringsAsFactors = FALSE),
       errors = cbind(case = case, variant = variants[[variant]],
                      rbind(lg_profile(fields), if (continuous) lg_spread(fields)), stringsAsFactors = FALSE))
})
write_fixture(list(
  fit = do.call(rbind, lapply(errors, `[[`, "fit")),
  errors = do.call(rbind, lapply(errors, `[[`, "errors")),
  provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generated_by, generated_at = stamp(),
    data = data_record(c("values", "gss82", "cheating", "faithful", "iris", "diabetes")),
    source = paste("Latent GOLD 6.1 Syntax module under Wine on the syntaxes kit/latentgold/{std,exp,jk,np}_*.lgs of",
                   "equivalence/se-identification: ML (Bayes constants 0), tolerance 1e-12, 50 start sets;",
                   "standarderrors (observed information), standarderrors=expected, =jackknife (delete one case)",
                   "and =npbootstrap (1000 resamples, seed 20261221, each refitted from the sample's estimates).",
                   "Stored as printed (four decimals): class sizes, response probabilities and means of the",
                   "Profile output and the variances and covariances of the Parameters output, each with its",
                   "standard error"))),
  "standard-error-variants-latentgold.json")

# Identification: every model of a listing with its ten random points.
cases <- utils::read.csv(file.path(data_folder, "identification-cases.csv"), stringsAsFactors = FALSE)
identification <- do.call(rbind, lapply(unique(cases$data), \(data) {
  lines <- iconv(readLines(lg_path(paste0("ident_", data)), warn = FALSE), "latin1", "UTF-8")
  # A model's block starts at "<case> - L² = ..." and holds its counts and
  # the table of the identification check.
  starts <- grep("^id[0-9]+ - L", lines)
  do.call(rbind, lapply(seq_along(starts), \(index) {
    block <- lines[seq(starts[[index]], if (index < length(starts)) starts[[index + 1L]] - 1L else length(lines))]
    value <- function(label) {
      line <- strsplit(grep(paste0("^", label, "\t"), block, value = TRUE)[[1L]], "\t")[[1L]]
      as.numeric(line[[2L]])
    }
    at <- grep("^ +Random set +rank deficiency", block)
    points <- block[at + seq_len(10L)]
    stopifnot("ten random points are listed" = all(grepl("^ +[0-9]+ +[0-9]+ *$", points)))
    deficiency <- as.integer(sub("^ +[0-9]+ +([0-9]+) *$", "\\1", points))
    data.frame(case = sub(" - L.*$", "", block[[1L]]), n_parameters = value("Number of parameters \\(Npar\\)"),
               log_likelihood = value("Log-likelihood \\(LL\\)"),
               non_identified = if (any(grepl("^Non-identified parameters\t", block))) value("Non-identified parameters") else 0,
               deficiency_min = min(deficiency), deficiency_max = max(deficiency),
               deficiency = paste(deficiency, collapse = " "), stringsAsFactors = FALSE)
  }))
}))
stopifnot("every case of identification-cases.csv has a listing" = setequal(identification$case, cases$case))
write_fixture(list(
  cases = identification[match(cases$case, identification$case), ],
  provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generated_by, generated_at = stamp(),
    data = data_record(c("values", "carcinoma", "gss82", "identification-cases")),
    source = paste("Latent GOLD 6.1 Syntax module under Wine on kit/latentgold/ident_*.lgs of",
                   "equivalence/se-identification, output option `identification` (the rank of the Jacobian at",
                   "10 random parameter sets): per model the number of parameters, the number of non-identified",
                   "parameters of the model summary and the rank deficiency at each random set"))),
  "identification-latentgold.json")
cat("fixtures written to", target, "\n")
