# Writes fixtures/constraints-covariates-mplus.json and
# fixtures/constraints-covariates-latentgold.json, the stored references of
# test-constraints-covariates.R, from the runs of the kit
# equivalence/constraints-covariates/ (its README.md), and copies the kit's
# data to tests/equivalence/data/:
#
#   Mplus 9.1.1 Demo   covlpa, covlca (MLR, the default) and the same two with
#                      ESTIMATOR = ML, INFORMATION = OBSERVED (`<case>ml.out`);
#                      `c ON x`, STARTS 100 20, MCONVERGENCE 1e-9.
#   Latent GOLD 6.1    covlpa, covlca, `Cluster <- 1 + x` (standard errors from
#                      the observed information).
#
#   fit         case, estimator, log likelihood, free parameters, as printed
#   parameters  case, estimator, class, kind ("mean", "variance",
#               "threshold" (Mplus u$1), "logit" (Latent GOLD's u(1) against
#               u(0)), "coefficient" (Mplus C#1 against the last class;
#               Latent GOLD's Cluster(2) against the first)), name (the
#               indicator, or the coefficient's term "(Intercept)" or "x"),
#               estimate and standard error as printed (NA where the program
#               holds the parameter fixed).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-constraints-covariates.R

kit <- file.path("equivalence", "constraints-covariates")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/constraints-covariates is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
cases <- c("covlpa", "covlca")
invisible(file.copy(file.path(kit, paste0(cases, ".csv")),
                    file.path(data_dir, paste0("constraints-", cases, ".csv")), overwrite = TRUE))
data_files <- file.path(data_dir, paste0("constraints-", cases, ".csv"))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))

# Every field read is a printed number; "." (Latent GOLD's fixed error) is
# mapped to NA before it gets here.
number <- function(text) as.numeric(text)
carry_down <- function(values) {
  Reduce(function(previous, current) if (is.na(current)) previous else current,
         values, accumulate = TRUE)
}

# --- Mplus ----------------------------------------------------------------

mplus_fit <- function(lines, case, estimator) {
  statistic <- function(pattern) {
    number(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  data.frame(case = case, estimator = estimator,
             log_likelihood = statistic("H0 Value"),
             n_parameters = statistic("Number of Free Parameters"))
}

mplus_parameters <- function(lines, case, estimator) {
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  class_line <- regmatches(block, regexec("^Latent Class ([0-9]+)$", block))
  section <- ifelse(lengths(class_line) > 0L,
                    vapply(class_line, function(m) if (length(m)) m[[2L]] else "", ""),
                    ifelse(grepl("^Categorical Latent Variables", block), "categorical", NA))
  section <- carry_down(section)
  header <- ifelse(grepl("^ [A-Z][A-Za-z]+$", block), trimws(block),
                   ifelse(grepl("^ C#[0-9]+ +ON$", block), "ON", NA))
  header <- carry_down(header)
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  label <- vapply(values[rows], `[[`, "", 2L)
  estimate <- number(vapply(values[rows], `[[`, "", 3L))
  se <- number(vapply(values[rows], `[[`, "", 4L))
  test <- vapply(values[rows], `[[`, "", 5L)
  in_class <- grepl("^[0-9]+$", section[rows])
  kind <- ifelse(in_class,
                 c(Means = "mean", Variances = "variance", Thresholds = "threshold")[header[rows]],
                 "coefficient")
  # One covariate: `C#1 ON X` is its slope, `Intercepts C#1` the intercept.
  class <- rep(1L, length(rows))
  class[in_class] <- as.integer(section[rows][in_class])
  name <- ifelse(kind == "coefficient",
                 ifelse(header[rows] == "ON", tolower(label), "(Intercept)"),
                 tolower(sub("\\$.*$", "", label)))
  # A parameter the model holds is printed with an error of 0 and a test of 999.
  fixed <- se == 0 & test == "999.000"
  data.frame(case = case, estimator = estimator, class = class, kind = unname(kind),
             name = name, estimate = estimate, se = ifelse(fixed, NA_real_, se),
             stringsAsFactors = FALSE)
}

mplus_runs <- expand.grid(case = cases, estimator = c("MLR", "ML"), stringsAsFactors = FALSE)
mplus_read <- lapply(seq_len(nrow(mplus_runs)), function(i) {
  case <- mplus_runs$case[[i]]
  estimator <- mplus_runs$estimator[[i]]
  path <- file.path(kit, "mplus-demo",
                    paste0(case, if (identical(estimator, "ML")) "ml" else "", ".out"))
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  stopifnot("the run ended normally" =
              any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  list(fit = mplus_fit(lines, case, estimator),
       parameters = mplus_parameters(lines, case, estimator))
})
mplus <- list(
  fit = do.call(rbind, lapply(mplus_read, `[[`, "fit")),
  parameters = do.call(rbind, lapply(mplus_read, `[[`, "parameters")),
  provenance = list(
    program = "Mplus", version = "9.1.1 Demo",
    generated_by = "tests/equivalence/fixtures/make-constraints-covariates.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/constraints-covariates/mplus-demo/*.out: Mplus 9.1.1 Demo,",
                   "TYPE = MIXTURE, c ON x, MLR (default) and ESTIMATOR = ML,",
                   "INFORMATION = OBSERVED")))

# --- Latent GOLD ------------------------------------------------------------

latentgold_read <- function(case) {
  lines <- sub("\r$", "", readLines(file.path(kit, "latentgold", paste0(case, ".lst")),
                                    warn = FALSE, encoding = "latin1"))
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) number(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  fit <- data.frame(case = case, estimator = "ML",
                    log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                    n_parameters = statistic("Number of parameters \\(Npar\\)"))
  start <- grep("^Regression Parameters", lines)[[1L]]
  end <- grep("^Paired Comparisons", lines)[[1L]]
  variances_at <- grep("^Variances", lines)
  rows <- Filter(function(i) {
    i > start && i < end && length(fields[[i]]) >= 7L && fields[[i]][[1L]] != "term" &&
      nzchar(fields[[i]][[1L]])
  }, seq_along(lines))
  parameters <- do.call(rbind, lapply(rows, function(i) {
    f <- fields[[i]]
    estimate <- number(f[[6L]])
    se <- if (identical(f[[7L]], ".")) NA_real_ else number(f[[7L]])
    cluster <- regmatches(f[[1L]], regexec("^Cluster\\(([0-9]+)\\)$", f[[1L]]))[[1L]]
    if (length(cluster)) {
      # Cluster 1 is the reference (parameters=first): its row is all zero.
      if (identical(cluster[[2L]], "1")) return(NULL)
      return(data.frame(case = case, estimator = "ML", class = 2L, kind = "coefficient",
                        name = if (identical(f[[3L]], "1")) "(Intercept)" else trimws(f[[3L]]),
                        estimate = estimate, se = se, stringsAsFactors = FALSE))
    }
    class <- as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", f[[5L]]))
    response <- regmatches(f[[1L]], regexec("^(\\w+)\\(([0-9]+)\\)$", f[[1L]]))[[1L]]
    if (length(response)) {
      # u(0) is the reference category: its row is zero.
      if (identical(response[[3L]], "0")) return(NULL)
      return(data.frame(case = case, estimator = "ML", class = class, kind = "logit",
                        name = response[[2L]], estimate = estimate, se = se,
                        stringsAsFactors = FALSE))
    }
    data.frame(case = case, estimator = "ML", class = class,
               kind = if (length(variances_at) && i > variances_at[[1L]]) "variance" else "mean",
               name = f[[1L]], estimate = estimate, se = se, stringsAsFactors = FALSE)
  }))
  list(fit = fit, parameters = parameters)
}
latentgold_runs <- lapply(cases, latentgold_read)
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_runs, `[[`, "fit")),
  parameters = do.call(rbind, lapply(latentgold_runs, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-constraints-covariates.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/constraints-covariates/latentgold/*.lst: Latent GOLD 6.1",
                   "syntax, Cluster <- 1 + x, parameters=first, Bayes constants 0")))

jsonlite::write_json(mplus, file.path(fixture_dir, "constraints-covariates-mplus.json"),
                     digits = NA, auto_unbox = TRUE, pretty = TRUE, na = "null")
jsonlite::write_json(latentgold, file.path(fixture_dir, "constraints-covariates-latentgold.json"),
                     digits = NA, auto_unbox = TRUE, pretty = TRUE, na = "null")
