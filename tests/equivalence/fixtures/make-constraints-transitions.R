# Writes fixtures/constraints-transitions-mplus.json and
# fixtures/constraints-transitions-latentgold.json, the stored references of
# test-constraints-transitions.R, from the runs of the kit
# equivalence/constraints-transitions/ (its README.md), and copies the kit's
# data to tests/equivalence/data/:
#
#   Mplus 9.1.1 Demo   lta2 and lta3 under MLR (the default) and under
#                      ESTIMATOR = ML, INFORMATION = OBSERVED (`<case>ml.out`),
#                      PARAMETERIZATION = PROBABILITY, STARTS 400 100.
#   Latent GOLD 6.1    lta2 (restrictions on the Markov logits),
#                      `parameters=first`.
#
#   fit         case, estimator, log likelihood, free parameters
#   parameters  case, estimator, kind ("mean", "variance", "initial",
#               "transition"; Latent GOLD also "initial_logit", the logit of
#               profile 2 against profile 1), from (the profile, or the
#               profile moved from), to (the indicator, or the profile moved
#               to or started in), estimate and standard error as printed (NA
#               where the program holds the parameter fixed).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-constraints-transitions.R

kit <- file.path("equivalence", "constraints-transitions")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/constraints-transitions is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
cases <- c("lta2", "lta3")
data_files <- file.path(data_dir, paste0("constraints-", cases, ".csv"))
invisible(file.copy(file.path(kit, paste0(cases, ".csv")), data_files, overwrite = TRUE))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
carry <- function(values) {
  Reduce(function(previous, current) if (is.na(current)) previous else current,
         values, accumulate = TRUE)
}

# --- Mplus ----------------------------------------------------------------

mplus_read <- function(case, estimator) {
  file <- file.path(kit, "mplus-demo", paste0(case, if (estimator == "ML") "ml", ".out"))
  lines <- readLines(file)
  statistic <- function(pattern) {
    as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(case = case, estimator = estimator,
                    log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"))
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  # The part of the output a line is in: the first occasion's measurement
  # ("C1"), a later occasion's, or the categorical latent variables.
  part <- carry(ifelse(grepl("^Parameters for Class-specific Model Parts of", block),
                       sub("^.* of ", "", block),
                       ifelse(grepl("^Categorical Latent Variables", block), "categorical", NA)))
  class <- carry(ifelse(grepl("^Latent Class C1#[0-9]+$", block),
                        sub("^Latent Class C1#", "", block), NA))
  header <- carry(ifelse(grepl("^ [A-Z][A-Za-z0-9# ]+$", block), trimws(block), NA))
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L & part %in% c("C1", "categorical") &
                  !grepl("^C3#", header))
  field <- function(i) vapply(values[rows], `[[`, "", i)
  label <- field(2L)
  estimate <- as.numeric(field(3L))
  se <- as.numeric(field(4L))
  test <- field(5L)
  head <- header[rows]
  categorical <- part[rows] == "categorical"
  # " Means" and " Variances" of a class; in the categorical part, a
  # transition block (" C2#k ON") or the initial probabilities (" Means").
  kind <- ifelse(!categorical, sub("s$", "", tolower(head)),
                 ifelse(grepl("ON$", head), "transition", "initial"))
  indicator <- c(A1 = "y1", B1 = "y2")
  origin <- as.integer(ifelse(grepl("^C1#[0-9]+$", label), sub("^C1#", "", label), NA))
  parameters <- data.frame(
    case = case, estimator = estimator, kind = kind,
    from = ifelse(kind == "transition", origin,
                  ifelse(kind == "initial", NA_integer_, as.integer(class[rows]))),
    to = ifelse(kind == "transition", sub("^C2#([0-9]+) +ON$", "\\1", head),
                ifelse(kind == "initial", sub("^C1#", "", label), unname(indicator[label]))),
    estimate = estimate,
    # Mplus prints a fixed parameter's error as 0.000 with 999.000 after it.
    se = ifelse(test == "999.000" & se == 0, NA_real_, se), stringsAsFactors = FALSE)
  list(fit = fit, parameters = parameters)
}

mplus_all <- unlist(lapply(cases, function(case) {
  lapply(c("MLR", "ML"), function(estimator) mplus_read(case, estimator))
}), recursive = FALSE)
mplus <- list(
  fit = do.call(rbind, lapply(mplus_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(mplus_all, `[[`, "parameters")),
  provenance = list(
    program = "Mplus", version = "9.1.1 Demo",
    generated_by = "tests/equivalence/fixtures/make-constraints-transitions.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/constraints-transitions/mplus-demo/*.out: Mplus 9.1.1",
                   "Demo, PARAMETERIZATION = PROBABILITY, STARTS 400 100, MLR and ML",
                   "with the observed information")))

# --- Latent GOLD ------------------------------------------------------------

latentgold_read <- function(case) {
  lines <- iconv(readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE),
                 "latin1", "UTF-8")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) as.numeric(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  fit <- data.frame(case = case, estimator = "ML",
                    log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                    n_parameters = statistic("Number of parameters \\(Npar\\)"))
  number <- function(text) if (identical(text, ".")) NA_real_ else as.numeric(text)
  profile_of <- function(text) as.integer(sub("^.*\\(([0-9]+)\\)$", "\\1", text))
  # The initial logit of profile 2 against profile 1.
  initial <- fields[[grep("^State\\[=0\\]\\(2\\)\t<-", lines)[[1L]]]]
  # Means and variances: `y <- 1 | State(k)` and `y | State(k)`.
  measurement <- Filter(function(f) length(f) >= 7L && f[[1L]] %in% c("y1", "y2") &&
                          grepl("^State\\(", f[[5L]]), fields)
  measurement_rows <- do.call(rbind, lapply(measurement, function(f) {
    data.frame(case = case, estimator = "ML",
               kind = if (identical(f[[2L]], "<-")) "mean" else "variance",
               from = profile_of(f[[5L]]), to = f[[1L]],
               estimate = number(f[[6L]]), se = number(f[[7L]]), stringsAsFactors = FALSE)
  }))
  # The transition probabilities of the Profile output: one line per
  # destination, an estimate and an error per origin.
  header <- grep("^ \tState\\[-1\\]", lines)[[1L]]
  n_profiles <- 2L
  transition_rows <- do.call(rbind, lapply(seq_len(n_profiles), function(to) {
    f <- fields[[header + 2L + to]]
    data.frame(case = case, estimator = "ML", kind = "transition",
               from = seq_len(n_profiles), to = as.character(to),
               estimate = as.numeric(f[2L * seq_len(n_profiles)]),
               se = as.numeric(f[2L * seq_len(n_profiles) + 1L]), stringsAsFactors = FALSE)
  }))
  # Latent GOLD prints a fixed probability's error as 0.0000.
  transition_rows$se[transition_rows$se == 0] <- NA_real_
  list(fit = fit, parameters = rbind(
    data.frame(case = case, estimator = "ML", kind = "initial_logit", from = NA_integer_,
               to = "2", estimate = number(initial[[6L]]), se = number(initial[[7L]]),
               stringsAsFactors = FALSE),
    measurement_rows, transition_rows))
}

latentgold_all <- lapply("lta2", latentgold_read)
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(latentgold_all, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-constraints-transitions.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs[1L],
    source = paste("equivalence/constraints-transitions/latentgold/lta2.lst: Latent GOLD",
                   "6.1 syntax, a dynamic nominal latent variable with restrictions on",
                   "its Markov logits, 100 start sets, tolerance 1e-12")))

jsonlite::write_json(mplus, file.path(fixture_dir, "constraints-transitions-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(latentgold, file.path(fixture_dir, "constraints-transitions-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
