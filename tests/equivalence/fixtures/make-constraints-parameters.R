# Writes fixtures/constraints-parameters-mplus.json and
# fixtures/constraints-parameters-latentgold.json, the stored references of
# test-constraints-parameters.R, from the runs of the kit
# equivalence/constraints-parameters/ (its README.md), and copies the kit's
# data to tests/equivalence/data/:
#
#   Mplus 9.1.1 Demo   lpa2, lpa3, lpa3fix, mixed (MLR, the default) and the
#                      same four with ESTIMATOR = ML, INFORMATION = OBSERVED
#                      (`<case>ml.out`); STARTS 100 25 or 200 50, LOGCRITERION
#                      1e-10, RLOGCRITERION 1e-12, MCONVERGENCE 1e-9.
#   Latent GOLD 6.1    lpa2, lpa3fix, mixed (standard errors from the
#                      observed information); lpa3's proportion restriction
#                      (one class at 0.5, the others free) is not linear in
#                      Latent GOLD's logits, so it has no Latent GOLD run.
#
#   fit         case, estimator, log likelihood, free parameters, AIC, BIC
#               (Mplus), as printed
#   parameters  case, estimator, class (NA for a parameter the classes
#               share), kind ("mean", "variance", "threshold" (Mplus u$1),
#               "logit" (Latent GOLD's u(1) against u(0)), "class_logit"
#               (Mplus C#k against the last class), "proportion", "new"
#               (Mplus's NEW parameter)), indicator, estimate and standard
#               error as printed (NA where the program holds the parameter
#               fixed).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-constraints-parameters.R

kit <- file.path("equivalence", "constraints-parameters")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/constraints-parameters is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
cases <- c("lpa2", "lpa3", "mixed")
invisible(file.copy(file.path(kit, paste0(cases, ".csv")),
                    file.path(data_dir, paste0("constraints-", cases, ".csv")), overwrite = TRUE))
data_files <- file.path(data_dir, paste0("constraints-", cases, ".csv"))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))

# Every field read is a printed number; "." (Latent GOLD's fixed error) is
# mapped to NA before it gets here.
number <- function(text) as.numeric(text)

# --- Mplus ----------------------------------------------------------------

mplus_fit <- function(lines, case, estimator) {
  statistic <- function(pattern) {
    number(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  data.frame(case = case, estimator = estimator,
             log_likelihood = statistic("H0 Value"),
             n_parameters = statistic("Number of Free Parameters"),
             aic = statistic("Akaike \\(AIC\\)"), bic = statistic("Bayesian \\(BIC\\)"))
}

mplus_parameters <- function(lines, case, estimator) {
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  class_line <- regmatches(block, regexec("^Latent Class ([0-9]+)$", block))
  section <- ifelse(lengths(class_line) > 0L,
                    vapply(class_line, function(m) if (length(m)) m[[2L]] else "", ""),
                    ifelse(grepl("^Categorical Latent Variables", block), "categorical",
                           ifelse(grepl("^New/Additional Parameters", block), "new", NA)))
  # Carry the last section and header down to every value line.
  section <- Reduce(function(previous, current) if (is.na(current)) previous else current,
                    section, accumulate = TRUE)
  header <- ifelse(grepl("^ [A-Z][A-Za-z]+$", block), trimws(block), NA)
  header <- Reduce(function(previous, current) if (is.na(current)) previous else current,
                   header, accumulate = TRUE)
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  label <- vapply(values[rows], `[[`, "", 2L)
  estimate <- number(vapply(values[rows], `[[`, "", 3L))
  se <- number(vapply(values[rows], `[[`, "", 4L))
  test <- vapply(values[rows], `[[`, "", 5L)
  kind <- ifelse(section[rows] == "categorical", "class_logit",
           ifelse(section[rows] == "new", "new",
            c(Means = "mean", Variances = "variance", Thresholds = "threshold")[header[rows]]))
  in_class <- grepl("^[0-9]+$", section[rows])
  class <- rep(NA_integer_, length(rows))
  class[kind == "class_logit"] <- as.integer(sub("^C#", "", label[kind == "class_logit"]))
  class[in_class] <- as.integer(section[rows][in_class])
  indicator <- ifelse(kind %in% c("mean", "variance"), tolower(label),
                      ifelse(kind == "threshold", tolower(sub("\\$.*$", "", label)), NA))
  # A parameter the model holds is printed with an error of 0 and a test of
  # 999.
  fixed <- se == 0 & test == "999.000"
  parameters <- data.frame(case = case, estimator = estimator, class = class, kind = kind,
                           indicator = indicator, estimate = estimate,
                           se = ifelse(fixed, NA_real_, se), stringsAsFactors = FALSE)
  header_at <- grep("BASED ON THE ESTIMATED MODEL", lines)[[1L]]
  window <- lines[header_at + seq_len(10L)]
  shares <- regmatches(window, regexec("^ +([0-9]+) +([0-9.]+) +([0-9.]+)$", window))
  shares <- shares[lengths(shares) > 0L]
  rbind(parameters, data.frame(
    case = case, estimator = estimator,
    class = vapply(shares, function(m) as.integer(m[[2L]]), 1L), kind = "proportion",
    indicator = NA_character_, estimate = vapply(shares, function(m) number(m[[4L]]), 1),
    se = NA_real_, stringsAsFactors = FALSE))
}

mplus_cases <- c("lpa2", "lpa3", "lpa3fix", "mixed")
mplus_runs <- expand.grid(case = mplus_cases, estimator = c("MLR", "ML"), stringsAsFactors = FALSE)
mplus_read <- lapply(seq_len(nrow(mplus_runs)), function(i) {
  case <- mplus_runs$case[[i]]
  estimator <- mplus_runs$estimator[[i]]
  path <- file.path(kit, "mplus-demo",
                    paste0(case, if (identical(estimator, "ML")) "ml" else "", ".out"))
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  stopifnot("the run ended normally" = !any(grepl("DID NOT TERMINATE NORMALLY", lines)))
  list(fit = mplus_fit(lines, case, estimator),
       parameters = mplus_parameters(lines, case, estimator))
})
mplus <- list(
  fit = do.call(rbind, lapply(mplus_read, `[[`, "fit")),
  parameters = do.call(rbind, lapply(mplus_read, `[[`, "parameters")),
  provenance = list(
    program = "Mplus", version = "9.1.1 Demo",
    generated_by = "tests/equivalence/fixtures/make-constraints-parameters.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/constraints-parameters/mplus-demo/*.out: Mplus 9.1.1 Demo,",
                   "TYPE = MIXTURE, MLR (default) and ESTIMATOR = ML, INFORMATION = OBSERVED")))

# --- Latent GOLD ------------------------------------------------------------

latentgold_read <- function(case, file) {
  lines <- sub("\r$", "", readLines(file.path(kit, "latentgold", paste0(file, ".lst")),
                                    warn = FALSE, encoding = "latin1"))
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) {
    number(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  }
  fit <- data.frame(case = case, estimator = "ML",
                    log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                    n_parameters = statistic("Number of parameters \\(Npar\\)"),
                    aic = NA_real_, bic = NA_real_)
  start <- grep("^Regression Parameters", lines)[[1L]]
  end <- grep("^Paired Comparisons", lines)[[1L]]
  in_variances <- seq_along(lines) > grep("^Variances", lines)[[1L]]
  rows <- Filter(function(i) {
    i > start && i < end && length(fields[[i]]) >= 7L && fields[[i]][[1L]] != "term" &&
      nzchar(fields[[i]][[1L]]) && !grepl("^Cluster", fields[[i]][[1L]])
  }, seq_along(lines))
  parameters <- do.call(rbind, lapply(rows, function(i) {
    f <- fields[[i]]
    class_text <- regmatches(f[[5L]], regexec("^Cluster\\(([0-9]+)\\)$", f[[5L]]))[[1L]]
    class <- if (length(class_text)) as.integer(class_text[[2L]]) else NA_integer_
    name <- f[[1L]]
    category <- regmatches(name, regexec("^(\\w+)\\(([0-9]+)\\)$", name))[[1L]]
    kind <- if (in_variances[[i]]) "variance" else if (length(category)) "logit" else "mean"
    data.frame(case = case, estimator = "ML", class = class, kind = kind,
               indicator = if (length(category)) category[[2L]] else name,
               category = if (length(category)) category[[3L]] else NA_character_,
               estimate = number(f[[6L]]),
               se = if (identical(f[[7L]], ".")) NA_real_ else number(f[[7L]]),
               stringsAsFactors = FALSE)
  }))
  # u(0), the reference category, is 0 by definition.
  parameters <- parameters[!(parameters$kind == "logit" & parameters$category == "0"), ]
  size <- fields[[grep("^Size\t", lines)[[1L]]]]
  n_classes <- (length(Filter(nzchar, trimws(size))) - 1L) %/% 2L
  sizes <- data.frame(case = case, estimator = "ML", class = seq_len(n_classes),
                      kind = "proportion", indicator = NA_character_, category = NA_character_,
                      estimate = number(size[2L * seq_len(n_classes)]),
                      se = number(ifelse(size[2L * seq_len(n_classes) + 1L] == ".", NA,
                                         size[2L * seq_len(n_classes) + 1L])),
                      stringsAsFactors = FALSE)
  list(fit = fit, parameters = rbind(parameters, sizes))
}

latentgold_cases <- c(lpa2 = "lpa2", lpa3fix = "lpa3fix", mixed = "mixed")
latentgold_read_all <- lapply(names(latentgold_cases), function(case) {
  latentgold_read(case, latentgold_cases[[case]])
})
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_read_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(latentgold_read_all, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-constraints-parameters.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/constraints-parameters/latentgold/*.lst: Latent GOLD 6.1",
                   "syntax, 100 start sets, tolerance 1e-12, standard errors from the",
                   "observed information")))

jsonlite::write_json(mplus, file.path(fixture_dir, "constraints-parameters-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(latentgold, file.path(fixture_dir, "constraints-parameters-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
