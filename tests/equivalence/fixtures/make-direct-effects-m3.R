# Writes fixtures/direct-effects-m3-mplus.json and
# fixtures/direct-effects-m3-latentgold.json, the stored references of
# test-direct-effects-m3.R, from the runs of the kits
# equivalence/direct-effects-varying/ (ledger rows LCA-09, REG-12) and
# equivalence/direct-effects-ordinal-count/ (LCA-08), and copies the kits'
# data to tests/equivalence/data/direct-m3-<case>.csv.
#
#   Mplus 9.1.1 Demo   v1 v2 v3 o1 o3 o4 p1 p2 n1 z1, each with ESTIMATOR = ML,
#                      INFORMATION = OBSERVED (`<case>.out`) and MLR
#                      (`<case>-mlr.out`); STARTS 200 50, LOGCRITERION 1e-10,
#                      RLOGCRITERION 1e-12, MCONVERGENCE 1e-9.
#   Latent GOLD 6.1    v1 v2 v3 o1 o2 o3 o4 p1 p2 n1 (observed information),
#                      100 start sets, tolerance 1e-12.
#
#   fit      case, estimator, log likelihood, free parameters, as printed
#   effects  case, estimator, class (as the program numbers them; NA for an
#            effect the classes share), indicator, estimate and standard
#            error of the direct effect of z, as printed
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-direct-effects-m3.R

kits <- file.path("equivalence", c("direct-effects-varying", "direct-effects-ordinal-count"))
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kits are restored" = all(dir.exists(kits)))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
data_sources <- c(file.path(kits[[1L]], "data", paste0(c("v1", "v2", "v3"), ".csv")),
                  file.path(kits[[2L]], "data", paste0(c("o", "o4", "p1", "p2", "n1", "z1"), ".csv")))
data_files <- file.path(data_dir, paste0("direct-m3-", basename(data_sources)))
stopifnot("every kit data file copied" = all(file.copy(data_sources, data_files, overwrite = TRUE)))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))

kit_of <- function(case) if (startsWith(case, "v")) kits[[1L]] else kits[[2L]]
# The effects the latents model shares across classes; Mplus prints a shared
# effect under every class, Latent GOLD once.
shared_cases <- c("v2", "o1", "o2", "o3", "p1", "n1", "z1")

# --- Mplus ----------------------------------------------------------------

mplus_read <- function(case, estimator) {
  file <- file.path(kit_of(case), "mplus",
                    paste0(case, if (identical(estimator, "MLR")) "-mlr" else "", ".out"))
  lines <- readLines(file)
  statistic <- function(pattern) {
    as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(case = case, estimator = estimator,
                    log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"))
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- start + grep("^(QUALITY OF NUMERICAL RESULTS|RESULTS IN PROBABILITY SCALE|LOGISTIC REGRESSION ODDS RATIO RESULTS)",
                      lines[-seq_len(start)])[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  # Carry the class and the `ON` header down to every value line.
  carry <- function(marks) {
    Reduce(function(previous, current) if (is.na(current)) previous else current,
           marks, accumulate = TRUE)
  }
  class <- carry(ifelse(grepl("^Latent Class [0-9]+$", block),
                        sub("^Latent Class ", "", block),
                        ifelse(grepl("^[A-Z]", block), "none", NA)))
  header <- carry(ifelse(grepl("^ \\S+ +ON$", block), tolower(sub("^ (\\S+) +ON$", "\\1", block)),
                         ifelse(grepl("^ [A-Z]", block), "none", NA)))
  values <- regmatches(block, regexec("^ {4}Z +(-?[0-9.]+) +(-?[0-9.]+) +", block))
  rows <- which(lengths(values) > 0L & header != "none")
  effects <- data.frame(case = case, estimator = estimator,
                        class = as.integer(class[rows]), indicator = header[rows],
                        estimate = as.numeric(vapply(values[rows], `[[`, "", 2L)),
                        se = as.numeric(vapply(values[rows], `[[`, "", 3L)))
  if (case %in% shared_cases) {
    # A shared effect is printed once per class, the same number; in v2, y1
    # is shared and y3 varies by class.
    shared <- if (identical(case, "v2")) effects$indicator == "y1" else rep(TRUE, nrow(effects))
    once <- effects[shared & !duplicated(effects$indicator), ]
    stopifnot("a shared effect prints the same in every class" =
                nrow(unique(effects[shared, c("indicator", "estimate", "se")])) == nrow(once))
    effects <- rbind(transform(once, class = NA_integer_), effects[!shared, ])
  }
  list(fit = fit, effects = effects)
}

mplus_cases <- c("v1", "v2", "v3", "o1", "o3", "o4", "p1", "p2", "n1", "z1")
mplus_all <- unlist(lapply(c("ML", "MLR"), function(estimator) {
  lapply(mplus_cases, mplus_read, estimator = estimator)
}), recursive = FALSE)
mplus <- list(
  fit = do.call(rbind, lapply(mplus_all, `[[`, "fit")),
  effects = do.call(rbind, lapply(mplus_all, `[[`, "effects")),
  provenance = list(
    program = "Mplus", version = "9.1.1 Demo",
    generated_by = "tests/equivalence/fixtures/make-direct-effects-m3.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/direct-effects-varying/mplus/*.out and",
                   "equivalence/direct-effects-ordinal-count/mplus/*.out: Mplus 9.1.1 Demo,",
                   "STARTS 200 50, ESTIMATOR = ML with INFORMATION = OBSERVED and MLR")))

# --- Latent GOLD ------------------------------------------------------------

latentgold_read <- function(case) {
  lines <- readLines(file.path(kit_of(case), "latentgold", paste0(case, ".lst")),
                     warn = FALSE, encoding = "latin1")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(pattern) {
    as.numeric(trimws(fields[[grep(pattern, lines)[[1L]]]][[2L]]))
  }
  fit <- data.frame(case = case, estimator = "ML",
                    log_likelihood = statistic("^Log-likelihood \\(LL\\)\t"),
                    n_parameters = statistic("^Number of parameters \\(Npar\\)\t"))
  # `o <- z` (shared) or `u(1) <- z | Cluster(k)` (by class); u(0), the
  # reference category, is zero by definition.
  rows <- which(vapply(fields, function(f) length(f) >= 5L && identical(f[[2L]], "<-") &&
                         identical(f[[3L]], "z"), logical(1)))
  effects <- do.call(rbind, lapply(fields[rows], function(f) {
    varying <- identical(f[[4L]], "|")
    # The estimate is the first number after the term: a continuous
    # dependent's shared row leaves two empty fields before it.
    at <- 3L + which(grepl("^-?[0-9.]+$", f[-(1:3)]))[[1L]]
    data.frame(case = case, estimator = "ML",
               class = if (varying) as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", f[[5L]])) else NA_integer_,
               indicator = sub("\\(1\\)$", "", f[[1L]]),
               category = regmatches(f[[1L]], regexpr("(?<=\\()[0-9]+(?=\\))", f[[1L]], perl = TRUE)) |>
                 (\(x) if (length(x)) x else NA_character_)(),
               estimate = as.numeric(f[[at]]),
               se = if (identical(f[[at + 1L]], ".")) NA_real_ else as.numeric(f[[at + 1L]]))
  }))
  effects <- effects[is.na(effects$category) | effects$category != "0",
                     setdiff(names(effects), "category")]
  list(fit = fit, effects = effects)
}

latentgold_cases <- c("v1", "v2", "v3", "o1", "o2", "o3", "o4", "p1", "p2", "n1")
latentgold_all <- lapply(latentgold_cases, latentgold_read)
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_all, `[[`, "fit")),
  effects = do.call(rbind, lapply(latentgold_all, `[[`, "effects")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-direct-effects-m3.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/direct-effects-varying/latentgold/*.lst and",
                   "equivalence/direct-effects-ordinal-count/latentgold/*.lst: Latent GOLD 6.1",
                   "syntax, 100 start sets, tolerance 1e-12, standard errors from the",
                   "observed information")))

stopifnot("every Mplus case has its effects" =
            setequal(unique(mplus$effects$case), mplus_cases),
          "every Latent GOLD case has its effects" =
            setequal(unique(latentgold$effects$case), latentgold_cases),
          "no missing estimate" = !anyNA(c(mplus$effects$estimate, latentgold$effects$estimate)))

jsonlite::write_json(mplus, file.path(fixture_dir, "direct-effects-m3-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(latentgold, file.path(fixture_dir, "direct-effects-m3-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
