# Writes fixtures/order-restrictions-latentgold.json and
# fixtures/order-restrictions-mplus.json, the stored references of
# test-order-restrictions.R, from the runs of the kit
# equivalence/order-restrictions/ (its README.md), and copies the kit's data
# to tests/equivalence/data/order-restrictions-<case>.csv:
#
#   Latent GOLD 6.1   d1, d1s, d1free, d3, d4, d5, d6, r1, r2: monotonicity
#                     restrictions `label = +;` / `label = -;`, 100 start sets,
#                     tolerance 1e-12, `parameters=first`, standard errors from
#                     the observed information.
#   Mplus 9.1.1       d1, d3, d4, d6, r1, r2: MODEL CONSTRAINT (inequalities for
#                     the signs; squared NEW parameters for the steps of a
#                     factor), ESTIMATOR = ML, INFORMATION = OBSERVED,
#                     STARTS 200 50.
#
#   fit         case, log likelihood, free parameters as the program counts
#               them, and (Latent GOLD) its activated constraints
#   parameters  case, class (the program's number; NA for a class logit), kind
#               ("coefficient", "residual_variance", "class_logit" (Mplus:
#               class 1 against the last; Latent GOLD: class k against the
#               first)), term ("(Intercept)" or the design column as latents
#               names it), estimate and standard error as printed (NA where
#               the program prints none: a coefficient on its bound).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-order-restrictions.R

kit <- file.path("equivalence", "order-restrictions")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/order-restrictions is there" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
data_cases <- c("d1", "d3", "d4", "d5", "d6", "r1", "r2")
data_files <- file.path(data_dir, paste0("order-restrictions-", data_cases, ".csv"))
invisible(file.copy(file.path(kit, paste0(data_cases, ".csv")), data_files, overwrite = TRUE))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
number <- function(text) suppressWarnings(as.numeric(text))
# The factor of a case, whose categories 2, 3, ... are latents' columns <factor>2, ...
factors <- c(d4 = "dose", d6 = "level", r1 = "tension")

# --- Latent GOLD ------------------------------------------------------------

latentgold_read <- function(case) {
  lines <- iconv(readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE),
                 "latin1", "UTF-8")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) number(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  fit <- data.frame(case = case, log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                    n_parameters = statistic("Number of parameters \\(Npar\\)"),
                    activated = statistic("Activated Constraints"))
  start <- grep("^Regression Parameters", lines)[[1L]]
  end <- c(grep("^Paired Comparisons", lines), grep("^Profile", lines))[[1L]]
  rows <- Filter(function(i) {
    i > start && i < end && length(fields[[i]]) >= 5L && fields[[i]][[1L]] != "term" &&
      nzchar(fields[[i]][[1L]])
  }, seq_along(lines))
  parameters <- do.call(rbind, lapply(rows, function(i) {
    f <- fields[[i]]
    # Columns: with class-specific terms `y <- x | Cluster(k) coef s.e.`; in a
    # one-class model `y <- x coef s.e.`.
    wide <- length(f) >= 7L && f[[4L]] %in% c("|", "")
    estimate <- if (wide) f[[6L]] else f[[4L]]
    se <- if (wide) f[[7L]] else f[[5L]]
    logit <- grepl("^Cluster\\(", f[[1L]])
    variance <- !identical(f[[2L]], "<-")
    # The first category of a nominal predictor is the reference: no parameter.
    if (!logit && !variance && grepl("\\(1\\)$", f[[3L]])) return(NULL)
    class <- if (logit) as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", f[[1L]])) else
      if (wide && identical(f[[4L]], "|")) as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", f[[5L]])) else 1L
    term <- if (variance) NA_character_ else if (identical(f[[3L]], "1")) "(Intercept)" else
      gsub("[()]", "", f[[3L]])
    data.frame(case = case, class = class,
               kind = if (logit) "class_logit" else if (variance) "residual_variance" else "coefficient",
               term = term, estimate = number(estimate), se = number(se), stringsAsFactors = FALSE)
  }))
  # The first class's logit is the reference.
  parameters <- parameters[!(parameters$kind == "class_logit" & parameters$class == 1L), ]
  list(fit = fit, parameters = parameters)
}

latentgold_cases <- c("d1", "d1s", "d1free", "d3", "d4", "d5", "d6", "r1", "r2")
latentgold_all <- lapply(latentgold_cases, latentgold_read)
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(latentgold_all, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-order-restrictions.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/order-restrictions/latentgold/*.lst: Latent GOLD 6.1 syntax,",
                   "monotonicity restrictions (label = +; label = -;), 100 start sets,",
                   "tolerance 1e-12, standard errors from the observed information")))

# --- Mplus --------------------------------------------------------------------

mplus_read <- function(case) {
  lines <- readLines(file.path(kit, "mplus", paste0(case, ".out")))
  stopifnot("the Mplus run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  statistic <- function(pattern) {
    number(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(case = case, log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"))
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- min(c(grep("^QUALITY OF NUMERICAL RESULTS$", lines), grep("^New/Additional Parameters", lines)))
  block <- lines[(start + 1L):(end - 1L)]
  class_line <- regmatches(block, regexec("^Latent Class ([0-9]+)$", block))
  section <- ifelse(lengths(class_line) > 0L,
                    vapply(class_line, function(m) if (length(m)) m[[2L]] else "", ""),
                    ifelse(grepl("^Categorical Latent Variables", block), "categorical", NA))
  # A one-class model has no class header: its rows are class 1's.
  section[[1L]] <- if (is.na(section[[1L]])) "1" else section[[1L]]
  section <- Reduce(function(previous, current) if (is.na(current)) previous else current,
                    section, accumulate = TRUE)
  header <- ifelse(grepl("^ [A-Z][A-Za-z#0-9 ]+$", block), trimws(block), NA)
  header <- Reduce(function(previous, current) if (is.na(current)) previous else current,
                   header, accumulate = TRUE)
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  label <- tolower(vapply(values[rows], `[[`, "", 2L))
  estimate <- number(vapply(values[rows], `[[`, "", 3L))
  se <- number(vapply(values[rows], `[[`, "", 4L))
  head <- header[rows]
  categorical <- section[rows] == "categorical"
  kind <- ifelse(categorical, "class_logit",
                 ifelse(head == "Residual Variances", "residual_variance", "coefficient"))
  # A dummy l<j> is the factor's category j; latents' column is <factor><j>.
  renamed <- if (case %in% names(factors)) sub("^l([0-9]+)$", paste0(factors[[case]], "\\1"), label) else label
  renamed <- ifelse(renamed == "e", "E", renamed)
  term <- ifelse(kind == "class_logit" | head == "Intercepts", "(Intercept)",
                 ifelse(kind == "residual_variance", NA_character_, renamed))
  parameters <- data.frame(
    case = case, class = as.integer(ifelse(categorical, sub("^c#", "", label), section[rows])),
    kind = kind, term = term, estimate = estimate,
    # Mplus prints 0.000 for the error of a parameter on its bound.
    se = ifelse(se == 0, NA_real_, se), stringsAsFactors = FALSE)
  list(fit = fit, parameters = parameters)
}

mplus_cases <- c("d1", "d3", "d4", "d6", "r1", "r2")
mplus_all <- lapply(mplus_cases, mplus_read)
mplus <- list(
  fit = do.call(rbind, lapply(mplus_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(mplus_all, `[[`, "parameters")),
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-order-restrictions.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = Filter(function(input) any(startsWith(basename(input$path),
                                                 paste0("order-restrictions-", mplus_cases))), inputs),
    source = paste("equivalence/order-restrictions/mplus/*.out: Mplus 9.1.1, MODEL CONSTRAINT,",
                   "ESTIMATOR = ML, INFORMATION = OBSERVED, STARTS 200 50")))

jsonlite::write_json(latentgold, file.path(fixture_dir, "order-restrictions-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(mplus, file.path(fixture_dir, "order-restrictions-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
