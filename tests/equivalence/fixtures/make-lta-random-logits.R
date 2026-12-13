# Writes the stored references of test-lta-random-logits.R from the runs of
# the kit equivalence/lta-two-level-random/ (its README.md), and copies the
# kit's data to tests/equivalence/data/:
#
#   fixtures/lta-random-logits-mplus.json
#     Mplus 9.1.1        User's Guide example 10.12 (ex10.12.dat): `ug`, the
#                        posted input with STARTS 100 25 (its default
#                        integration, STANDARD with 15 points per dimension);
#                        `ug_gh15` and `ug_gh30`, the same model with
#                        INTEGRATION = GAUSSHERMITE(15) and (30) and tight
#                        convergence criteria, started at the posted
#                        estimates (STARTS 0), `mplus-ug/*.out`.
#   fixtures/lta-random-logits-mplus-demo.json
#     Mplus 9.1.1 Demo   a, b, c: three items at two occasions, TYPE =
#                        TWOLEVEL MIXTURE with random intercepts of c1#1 and
#                        c2#1 on the between level, MLR, STARTS 40 10,
#                        INTEGRATION = GAUSSHERMITE(30) (b: 15, two
#                        dimensions), `mplus-demo/<case>.out`.
#   fixtures/lta-random-logits-latentgold.json
#     Latent GOLD 6.1    a to e: a dynamic latent variable with one or two
#                        group-level continuous factors (variance one) on its
#                        logits, `parameters=first`, 30 start sets, 50
#                        quadrature nodes (b: 8 sets, 20 nodes per factor),
#                        `latentgold/<case>.lst`.
#
#   fit         case, log likelihood, free parameters (Mplus also AIC, BIC and
#               the MLR scaling correction factor)
#   parameters  case, parameter, estimate and standard error as printed. The
#               names are the program's own parameters:
#     Mplus        c1_intercept, c1_on_x, c1_on_w, c2_intercept, c2_on_c1,
#                  c2_on_x, c2_on_w (the regressions of the class
#                  variables), between_c2_on_c1 (the regression of the random
#                  intercept of c2#1 on that of c1#1), variance_c1,
#                  variance_c2 (the (residual) variances of the random
#                  intercepts), threshold_item<i>_class_<k>,
#                  mean_item<i>_class_<k>, variance_item<i>.
#     Latent GOLD  initial_s<s>, initial_<x>_s<s>, move_<r><s> (logits against
#                  staying), destination_<x>_s<s> (a term without an origin),
#                  origin_<x>_r<r>_s<s> (a term by origin), with <x> a
#                  covariate or a factor (gcf, gcf1, gcf2); item_<y>_s<k> (the
#                  logit of category 1 against category 0), mean_<y>_s<k>,
#                  variance_<y>.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-lta-random-logits.R

kit <- file.path("equivalence", "lta-two-level-random")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/lta-two-level-random is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
generator <- "tests/equivalence/fixtures/make-lta-random-logits.R"
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
carry <- function(values) {
  Reduce(function(previous, current) if (is.na(current)) previous else current,
         values, accumulate = TRUE)
}

# --- data -------------------------------------------------------------------

cases <- c("a", "b", "c", "d", "e")
case_files <- file.path(data_dir, sprintf("lta-random-%s.csv", cases))
ug_file <- file.path(data_dir, "lta-random-ex10.12.dat")
stopifnot(all(file.copy(file.path(kit, "data", paste0(cases, ".csv")), case_files,
                        overwrite = TRUE)),
          file.copy(file.path(kit, "mplus-ug", "ex10.12.dat"), ug_file, overwrite = TRUE))
input <- function(path) list(path = path, sha256 = unname(tools::sha256sum(path)))
case_input <- function(case) input(case_files[[match(case, cases)]])

# --- Mplus ------------------------------------------------------------------

mplus_names <- c(
  "Within C2#1 ON C1#1" = "c2_on_c1", "Within C2#1 ON X" = "c2_on_x",
  "Within C1#1 ON X" = "c1_on_x", "Within Intercepts C1#1" = "c1_intercept",
  "Within Intercepts C2#1" = "c2_intercept", "Within Means C1#1" = "c1_intercept",
  "Within Means C2#1" = "c2_intercept", "Between C2#1 ON C1#1" = "between_c2_on_c1",
  "Between C1#1 ON W" = "c1_on_w", "Between C2#1 ON W" = "c2_on_w",
  "Between Residual Variances C1#1" = "variance_c1",
  "Between Residual Variances C2#1" = "variance_c2",
  "Between Variances C1#1" = "variance_c1", "Between Variances C2#1" = "variance_c2")

mplus_read <- function(case, file) {
  lines <- readLines(file)
  statistic <- function(pattern) {
    as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(case = case, log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"),
                    aic = statistic("Akaike \\(AIC\\)"), bic = statistic("Bayesian \\(BIC\\)"),
                    scaling = statistic("H0 Scaling Correction Factor"))
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  categorical <- seq_along(block) > grep("^Categorical Latent Variables", block)[[1L]]
  pattern <- carry(ifelse(grepl("^Latent Class Pattern", block),
                          trimws(sub("^Latent Class Pattern", "", block)), NA))
  level <- carry(ifelse(grepl("^(Within|Between) Level$", block), sub(" Level$", "", block), NA))
  header <- carry(ifelse(grepl("^ [A-Z]", block), gsub(" +", " ", trimws(block)), NA))
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  field <- function(i) vapply(values[rows], `[[`, "", i)
  label <- field(2L)
  # Mplus prints a fixed parameter's error as 0.000 with 999.000 after it.
  free <- field(5L) != "999.000"
  structural <- categorical[rows]
  key <- paste(level[rows], header[rows], label)
  stopifnot("every structural line of the Mplus output is named" =
              all(key[structural] %in% names(mplus_names)))
  # The measurement of the first occasion in its two classes: the patterns
  # (c1, c2) = (1, 1) and (2, 2).
  item <- sub("^[UY]1([0-9]+).*$", "item\\1", label)
  kind <- c(Thresholds = "threshold", Means = "mean", Variances = "variance")[header[rows]]
  class <- c("1 1" = 1L, "2 2" = 2L)[pattern[rows]]
  measurement <- !structural & free & grepl("^[UY]1[0-9]", label) & !is.na(class) & !is.na(kind)
  # Variances are held equal across the classes: one row, from class 1.
  measurement <- measurement & !(kind %in% "variance" & class %in% 2L)
  measurement_name <- ifelse(kind %in% "variance", sprintf("variance_%s", item),
                             sprintf("%s_%s_class_%d", kind, item, class))
  keep <- (structural & free) | measurement
  parameters <- data.frame(
    case = case,
    parameter = unname(ifelse(structural, mplus_names[key], measurement_name))[keep],
    estimate = as.numeric(field(3L))[keep], se = as.numeric(field(4L))[keep],
    stringsAsFactors = FALSE)
  stopifnot("the parameters read from the Mplus output are distinct" =
              !anyDuplicated(parameters$parameter),
            "one row per free parameter of the Mplus output" =
              nrow(parameters) == fit$n_parameters)
  list(fit = fit, parameters = parameters)
}

mplus_fixture <- function(runs, version, data, source) {
  list(fit = do.call(rbind, lapply(runs, `[[`, "fit")),
       parameters = do.call(rbind, lapply(runs, `[[`, "parameters")),
       provenance = list(program = "Mplus", version = version, generated_by = generator,
                         generated_at = stamp, data = data, source = source))
}

ug_runs <- c(ug = "ex10.12-starts100.out", ug_gh15 = "ex10.12-gh15.out",
             ug_gh30 = "ex10.12-gh30.out")
mplus_ug <- mplus_fixture(
  Map(function(case, file) mplus_read(case, file.path(kit, "mplus-ug", file)),
      names(ug_runs), ug_runs) |> unname(),
  "9.1.1", list(input(ug_file)),
  paste("equivalence/lta-two-level-random/mplus-ug/*.out: Mplus 9.1.1, User's Guide example",
        "10.12 (ex10.12.dat), TYPE = TWOLEVEL MIXTURE, MLR: as posted with STARTS 100 25",
        "(INTEGRATION = STANDARD, 15 points), and with INTEGRATION = GAUSSHERMITE(15) and",
        "GAUSSHERMITE(30), started at the posted estimates (STARTS 0), MCONVERGENCE 1e-6,",
        "LOGCRITERION 1e-7, RLOGCRITERION 1e-10"))
demo_cases <- c("a", "b", "c")
mplus_demo <- mplus_fixture(
  lapply(demo_cases, function(case) {
    mplus_read(case, file.path(kit, "mplus-demo", paste0(case, ".out")))
  }),
  "9.1.1 Demo", lapply(demo_cases, case_input),
  paste("equivalence/lta-two-level-random/mplus-demo/*.out: Mplus 9.1.1 Demo, TYPE = TWOLEVEL",
        "MIXTURE, random intercepts of c1#1 and c2#1 on the between level, MLR, STARTS 40 10,",
        "INTEGRATION = GAUSSHERMITE(30) (b: 15 per dimension), MCONVERGENCE 1e-6,",
        "LOGCRITERION 1e-7, RLOGCRITERION 1e-10"))

# --- Latent GOLD --------------------------------------------------------------

latentgold_name <- function(left, arrow, term, condition) {
  state <- sub("^.*\\(([0-9])\\)$", "\\1", left)
  variable <- sub("\\(.*$", "", left)
  origin <- sub("^State\\[-1\\]\\(([0-9])\\)$", "\\1", condition)
  measured <- sub("^State\\(([0-9])\\)$", "\\1", condition)
  term <- tolower(term)
  ifelse(arrow != "<-", paste0("variance_", left),
  ifelse(variable == "State[=0]",
         ifelse(term == "1", paste0("initial_s", state), sprintf("initial_%s_s%s", term, state)),
  ifelse(variable == "State" & term == "1", sprintf("move_%s%s", origin, state),
  ifelse(variable == "State" & condition == "", sprintf("destination_%s_s%s", term, state),
  ifelse(variable == "State", sprintf("origin_%s_r%s_s%s", term, origin, state),
  ifelse(grepl("(", left, fixed = TRUE), sprintf("item_%s_s%s", variable, measured),
         sprintf("mean_%s_s%s", variable, measured)))))))
}

latentgold_read <- function(case) {
  lines <- iconv(readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE),
                 "latin1", "UTF-8")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) as.numeric(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  fit <- data.frame(case = case, log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                    n_parameters = statistic("Number of parameters \\(Npar\\)"))
  start <- grep("^Regression Parameters", lines)[[1L]]
  end <- grep("^Variances / Covariances continuous latent", lines)[[1L]]
  # A parameter line, its empty cells and the bar dropped: the left side,
  # then for a regression "<-", the term and, when it has one, the condition
  # (`State(k)` or `State[-1](k)`); then the coefficient and its error ("."
  # for a reference category or a fixed value).
  number <- "^-?[0-9]+([.][0-9]+)?(e-?[0-9]+)?$"
  rows <- lapply(fields[(start + 1L):(end - 1L)], function(f) {
    tokens <- f[nzchar(trimws(f)) & f != "|"]
    regression <- length(tokens) >= 5L && identical(tokens[[2L]], "<-")
    rest <- if (regression) tokens[-(1:3)] else tokens[-1L]
    conditioned <- length(rest) > 0L && startsWith(rest[[1L]], "State")
    values <- if (conditioned) rest[-1L] else rest
    if (length(values) < 2L || !all(grepl(number, values[1:2]))) return(NULL)
    list(left = tokens[[1L]], arrow = if (regression) "<-" else "",
         term = if (regression) tokens[[3L]] else "",
         condition = if (conditioned) rest[[1L]] else "",
         estimate = as.numeric(values[[1L]]), se = as.numeric(values[[2L]]))
  })
  rows <- Filter(Negate(is.null), rows)
  part <- function(name) vapply(rows, function(row) as.character(row[[name]]), "")
  parameters <- data.frame(
    case = case,
    parameter = latentgold_name(part("left"), part("arrow"), part("term"), part("condition")),
    estimate = as.numeric(part("estimate")), se = as.numeric(part("se")),
    stringsAsFactors = FALSE)
  stopifnot("the parameters read from the Latent GOLD listing are distinct" =
              !anyDuplicated(parameters$parameter),
            "one row per free parameter of the Latent GOLD listing" =
              nrow(parameters) == fit$n_parameters)
  list(fit = fit, parameters = parameters)
}

latentgold_runs <- lapply(cases, latentgold_read)
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_runs, `[[`, "fit")),
  parameters = do.call(rbind, lapply(latentgold_runs, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generator, generated_at = stamp,
    data = lapply(cases, case_input),
    source = paste("equivalence/lta-two-level-random/latentgold/*.lst: Latent GOLD 6.1 syntax, a",
                   "dynamic nominal latent variable and group-level continuous factors of",
                   "variance one, 30 start sets, tolerance 1e-12, 50 quadrature nodes (b: 8",
                   "start sets, 20 nodes per factor), standard (observed information) errors")))

write <- function(content, name) {
  jsonlite::write_json(content, file.path(fixture_dir, name), auto_unbox = TRUE, digits = NA,
                       pretty = TRUE, na = "null")
}
write(mplus_ug, "lta-random-logits-mplus.json")
write(mplus_demo, "lta-random-logits-mplus-demo.json")
write(latentgold, "lta-random-logits-latentgold.json")
