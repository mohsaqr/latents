# Writes fixtures/constraints-coefficients-mplus.json and
# fixtures/constraints-coefficients-latentgold.json, the stored references of
# test-constraints-coefficients.R, from the runs of the kit
# equivalence/constraints-coefficients/ (its README.md), and copies the kit's
# data to tests/equivalence/data/:
#
#   Mplus 9.1.1 Demo   ex725, gauss3, pois2 (MLR, the default) and the same
#                      three with ESTIMATOR = ML, INFORMATION = OBSERVED
#                      (`<case>ml.out`); STARTS 200 50, LOGCRITERION 1e-10,
#                      RLOGCRITERION 1e-12, MCONVERGENCE 1e-9.
#   Latent GOLD 6.1    ex725, gauss3, pois2 (standard errors from the
#                      observed information), `parameters=first`.
#
#   fit         case, estimator, log likelihood, free parameters
#   parameters  case, estimator, class (NA for a parameter the classes
#               share or a class logit), kind ("coefficient",
#               "residual_variance", "class_logit" (Mplus: class k against
#               the last; Latent GOLD: class k against the first),
#               "proportion"), term ("(Intercept)" or a predictor, for a
#               class logit the class), estimate and standard error as
#               printed (NA where the program holds the parameter fixed).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-constraints-coefficients.R

kit <- file.path("equivalence", "constraints-coefficients")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/constraints-coefficients is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
cases <- c("ex725", "gauss3", "pois2")
invisible(file.copy(file.path(kit, paste0(cases, ".csv")),
                    file.path(data_dir, paste0("constraints-", cases, ".csv")), overwrite = TRUE))
data_files <- file.path(data_dir, paste0("constraints-", cases, ".csv"))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
number <- function(text) as.numeric(text)

# --- Mplus ----------------------------------------------------------------

mplus_read <- function(case, estimator) {
  file <- file.path(kit, "mplus-demo", paste0(case, if (estimator == "ML") "ml", ".out"))
  lines <- readLines(file)
  statistic <- function(pattern) {
    number(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(case = case, estimator = estimator,
                    log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"))
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  class_line <- regmatches(block, regexec("^Latent Class ([0-9]+)$", block))
  section <- ifelse(lengths(class_line) > 0L,
                    vapply(class_line, function(m) if (length(m)) m[[2L]] else "", ""),
                    ifelse(grepl("^Categorical Latent Variables", block), "categorical", NA))
  section <- Reduce(function(previous, current) if (is.na(current)) previous else current,
                    section, accumulate = TRUE)
  # A header names the block: " U1       ON", " Intercepts", " Residual
  # Variances", " Means" (class logits without covariates), " C#1      ON".
  header <- ifelse(grepl("^ [A-Z][A-Za-z#0-9 ]+$", block), trimws(block), NA)
  header <- Reduce(function(previous, current) if (is.na(current)) previous else current,
                   header, accumulate = TRUE)
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  label <- tolower(vapply(values[rows], `[[`, "", 2L))
  estimate <- number(vapply(values[rows], `[[`, "", 3L))
  se <- number(vapply(values[rows], `[[`, "", 4L))
  test <- vapply(values[rows], `[[`, "", 5L)
  head <- header[rows]
  categorical <- section[rows] == "categorical"
  logit_of <- ifelse(grepl("^C#[0-9]+ +ON$", head), sub("^C#([0-9]+) +ON$", "\\1", head),
                     ifelse(categorical, sub("^c#", "", label), NA))
  kind <- ifelse(categorical, "class_logit",
                 ifelse(head == "Residual Variances", "residual_variance", "coefficient"))
  term <- ifelse(categorical, ifelse(grepl("ON$", head), label, "(Intercept)"),
                 ifelse(head %in% c("Intercepts", "Residual Variances"), "(Intercept)", label))
  parameters <- data.frame(
    case = case, estimator = estimator,
    class = as.integer(ifelse(categorical, logit_of, section[rows])),
    kind = kind, term = ifelse(kind == "residual_variance", NA_character_, term),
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
    generated_by = "tests/equivalence/fixtures/make-constraints-coefficients.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/constraints-coefficients/mplus-demo/*.out: Mplus 9.1.1",
                   "Demo, STARTS 200 50, MLR and ML with the observed information")))

# --- Latent GOLD ------------------------------------------------------------

latentgold_read <- function(case) {
  lines <- iconv(readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE),
                 "latin1", "UTF-8")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) number(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  fit <- data.frame(case = case, estimator = "ML",
                    log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                    n_parameters = statistic("Number of parameters \\(Npar\\)"))
  start <- grep("^Regression Parameters", lines)[[1L]]
  end <- grep("^Paired Comparisons", lines)[[1L]]
  rows <- Filter(function(i) {
    i > start && i < end && length(fields[[i]]) >= 7L && fields[[i]][[1L]] != "term" &&
      nzchar(fields[[i]][[1L]])
  }, seq_along(lines))
  parameters <- do.call(rbind, lapply(rows, function(i) {
    f <- fields[[i]]
    logit <- grepl("^Cluster\\(", f[[1L]])
    if (logit) {
      class <- as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", f[[1L]]))
      term <- if (identical(f[[3L]], "1")) "(Intercept)" else f[[3L]]
      kind <- "class_logit"
      estimate <- f[[6L]]
      se <- f[[7L]]
    } else if (identical(f[[2L]], "<-")) {
      shared <- !identical(f[[4L]], "|")
      class <- if (shared) NA_integer_ else
        as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", f[[5L]]))
      term <- if (identical(f[[3L]], "1")) "(Intercept)" else f[[3L]]
      kind <- "coefficient"
      estimate <- f[[6L]]
      se <- f[[7L]]
    } else {
      return(NULL)
    }
    data.frame(case = case, estimator = "ML", class = class, kind = kind, term = term,
               estimate = number(estimate),
               se = if (identical(se, ".")) NA_real_ else number(se),
               stringsAsFactors = FALSE)
  }))
  # Residual variances: `y | Cluster(k)` with the estimate and its error.
  variances <- grep("^Variances", lines)
  variance_rows <- if (length(variances)) {
    at <- variances[[1L]] + 1L + seq_len(10L)
    at <- at[vapply(fields[at], function(f) length(f) >= 7L && grepl("^Cluster", f[[5L]]), TRUE)]
    do.call(rbind, lapply(at, function(i) {
      f <- fields[[i]]
      data.frame(case = case, estimator = "ML",
                 class = as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", f[[5L]])),
                 kind = "residual_variance", term = NA_character_,
                 estimate = number(f[[6L]]), se = number(f[[7L]]), stringsAsFactors = FALSE)
    }))
  }
  size <- fields[[grep("^Size\t", lines)[[1L]]]]
  n_classes <- (length(Filter(nzchar, trimws(size))) - 1L) %/% 2L
  sizes <- data.frame(case = case, estimator = "ML", class = seq_len(n_classes),
                      kind = "proportion", term = NA_character_,
                      estimate = number(size[2L * seq_len(n_classes)]),
                      se = number(size[2L * seq_len(n_classes) + 1L]),
                      stringsAsFactors = FALSE)
  list(fit = fit, parameters = rbind(parameters, variance_rows, sizes))
}

latentgold_all <- lapply(cases, latentgold_read)
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(latentgold_all, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-constraints-coefficients.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/constraints-coefficients/latentgold/*.lst: Latent GOLD 6.1",
                   "syntax, 100 start sets, tolerance 1e-12, standard errors from the",
                   "observed information")))

jsonlite::write_json(mplus, file.path(fixture_dir, "constraints-coefficients-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(latentgold, file.path(fixture_dir, "constraints-coefficients-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
