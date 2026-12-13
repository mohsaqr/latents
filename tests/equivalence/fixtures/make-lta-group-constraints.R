# Writes the stored references of test-lta-group-constraints.R from the runs
# of the kit equivalence/lta-group-partial/ (its README.md), and copies the
# kit's data to tests/equivalence/data/:
#
#   fixtures/lta-group-constraints-mplus.json
#     Mplus 9.1.1        User's Guide example 10.13 as posted (ex10.13.inp on
#                        ex10.13.dat, STARTS 100 25, MLR), `ug/ex10.13.out`.
#   fixtures/lta-group-constraints-mplus-demo.json
#     Mplus 9.1.1 Demo   a, b, c0, d: three items at two occasions, TYPE =
#                        TWOLEVEL MIXTURE with a between-level class, MLR,
#                        STARTS 40 10, `mplus-demo/<case>.out`.
#   fixtures/lta-group-constraints-latentgold.json
#     Latent GOLD 6.1    a, b, c, ug: a dynamic latent variable with a group
#                        latent class (GClass) on part of the Markov logits,
#                        `parameters=first`, 50 start sets, `latentgold/<case>.lst`.
#
#   fit         case, log likelihood, free parameters (Mplus also AIC, BIC and
#               the MLR scaling correction factor)
#   parameters  case, parameter, estimate and standard error as printed. The
#               names are the program's own parameters:
#     Mplus        c1_intercept, c1_on_cb, c1_on_x, c2_intercept, c2_on_cb,
#                  c2_on_c1 (the overall slope), c2_on_c1_cb (the slope
#                  printed for class cb#1), c2_on_x, cb_intercept, cb_on_w,
#                  threshold_<item>_class_<k>, mean_<item>_class_<k>,
#                  variance_<item>.
#     Latent GOLD  gclass_intercept, gclass_w, initial[_g<h>], initial_x,
#                  move_12[_g<h>], move_21[_g<h>] (logits against staying),
#                  x_12, x_21, destination_x, item_<item>_s<k> (the logit of
#                  category 1 against category 0).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-lta-group-constraints.R

kit <- file.path("equivalence", "lta-group-partial")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/lta-group-partial is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
generator <- "tests/equivalence/fixtures/make-lta-group-constraints.R"
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
carry <- function(values) {
  Reduce(function(previous, current) if (is.na(current)) previous else current,
         values, accumulate = TRUE)
}

# --- data -------------------------------------------------------------------

cases <- c("a", "b", "c", "d")
case_files <- file.path(data_dir, sprintf("lta-group-%s.csv", cases))
ug_file <- file.path(data_dir, "lta-group-ex10.13.dat")
stopifnot(all(file.copy(file.path(kit, "data", paste0(cases, ".csv")), case_files,
                        overwrite = TRUE)),
          file.copy(file.path(kit, "ug", "ex10.13.dat"), ug_file, overwrite = TRUE))
input <- function(path) list(path = path, sha256 = unname(tools::sha256sum(path)))
case_input <- function(case) input(case_files[[match(case, cases)]])

# --- Mplus ------------------------------------------------------------------

mplus_names <- c(
  "C2#1 ON C1#1" = "c2_on_c1", "C2#1 ON X" = "c2_on_x", "C1#1 ON X" = "c1_on_x",
  "C1#1 ON CB#1" = "c1_on_cb", "C2#1 ON CB#1" = "c2_on_cb", "CB#1 ON W" = "cb_on_w",
  "Intercepts C1#1" = "c1_intercept", "Intercepts C2#1" = "c2_intercept",
  "Intercepts CB#1" = "cb_intercept", "Means C1#1" = "c1_intercept",
  "Means C2#1" = "c2_intercept", "Means CB#1" = "cb_intercept")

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
  # The class of cb a line of the categorical part is printed for: "" for
  # the overall model, which a level line starts again.
  within_class <- carry(ifelse(grepl("^Latent Class CB#[0-9]+$", block),
                               sub("^Latent Class ", "", block),
                               ifelse(grepl("^(Within|Between) Level$", block), "", NA)))
  header <- carry(ifelse(grepl("^ [A-Z]", block), gsub(" +", " ", trimws(block)), NA))
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  field <- function(i) vapply(values[rows], `[[`, "", i)
  label <- field(2L)
  # Mplus prints a fixed parameter's error as 0.000 with 999.000 after it.
  free <- field(5L) != "999.000"
  structural <- categorical[rows]
  key <- paste(header[rows], label)
  stopifnot("every structural line of the Mplus output is named" =
              all(key[structural] %in% names(mplus_names)),
            "a class-specific structural line is the slope in cb#1" =
              all(within_class[rows][structural] %in% c("", "CB#1")))
  structural_name <- ifelse(within_class[rows] == "CB#1",
                            paste0(mplus_names[key], "_cb"), mplus_names[key])
  # The measurement of the first occasion in its two classes: the patterns
  # (cb, c1, c2) = (1, 1, 1) and (1, 2, 2).
  item <- tolower(sub("^([UY])1([0-9]+).*$", "\\1\\2", label))
  kind <- c(Thresholds = "threshold", Means = "mean", Variances = "variance")[header[rows]]
  class <- c("1 1 1" = 1L, "1 2 2" = 2L)[pattern[rows]]
  measurement <- !structural & free & grepl("^[UY]1[0-9]", label) & !is.na(class) & !is.na(kind)
  # Variances are held equal across the classes: one row, from class 1.
  measurement <- measurement & !(kind %in% "variance" & class %in% 2L)
  measurement_name <- ifelse(kind %in% "variance", sprintf("variance_%s", item),
                             sprintf("%s_%s_class_%d", kind, item, class))
  keep <- (structural & free) | measurement
  parameters <- data.frame(
    case = case, parameter = unname(ifelse(structural, structural_name, measurement_name))[keep],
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

mplus_ug <- mplus_fixture(
  list(mplus_read("ug", file.path(kit, "ug", "ex10.13.out"))), "9.1.1", list(input(ug_file)),
  paste("equivalence/lta-group-partial/ug/ex10.13.out: Mplus 9.1.1, User's Guide example",
        "10.13 as posted (ex10.13.inp, ex10.13.dat), TYPE = TWOLEVEL MIXTURE, MLR, STARTS 100 25"))
demo_cases <- c("a", "b", "c0", "d")
mplus_demo <- mplus_fixture(
  lapply(demo_cases, function(case) {
    mplus_read(case, file.path(kit, "mplus-demo", paste0(case, ".out")))
  }),
  "9.1.1 Demo", lapply(cases, case_input),
  paste("equivalence/lta-group-partial/mplus-demo/*.out: Mplus 9.1.1 Demo, TYPE = TWOLEVEL",
        "MIXTURE with a between-level class, MLR, STARTS 40 10; c0 is run on the data of c"))

# --- Latent GOLD --------------------------------------------------------------

latentgold_name <- function(left, term, condition) {
  group <- sub("^.*GClass\\(([0-9])\\).*$", "_g\\1", condition)
  group <- ifelse(grepl("GClass", condition), group, "")
  origin <- ifelse(grepl("State\\[-1\\]", condition),
                   sub("^.*State\\[-1\\]\\(([0-9])\\).*$", "\\1", condition), "")
  state <- sub("^.*State\\(([0-9])\\).*$", "\\1", condition)
  to <- sub("^.*\\(([0-9])\\)$", "\\1", left)
  variable <- sub("\\(.*$", "", left)
  ifelse(variable == "GClass", ifelse(term == "1", "gclass_intercept", paste0("gclass_", term)),
  ifelse(variable == "State[=0]", ifelse(term == "1", paste0("initial", group), "initial_x"),
  ifelse(variable == "State" & term == "1", paste0("move_", origin, to, group),
  ifelse(variable == "State" & origin == "", "destination_x",
  ifelse(variable == "State", paste0("x_", origin, to),
         sprintf("item_%s_s%s", variable, state))))))
}

latentgold_read <- function(case) {
  lines <- iconv(readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE),
                 "latin1", "UTF-8")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) as.numeric(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  fit <- data.frame(case = case, log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                    n_parameters = statistic("Number of parameters \\(Npar\\)"))
  start <- grep("^Regression Parameters", lines)[[1L]]
  end <- grep("^Paired Comparisons", lines)[[1L]]
  # A parameter line: left side, "<-", term, "|" or nothing, the condition,
  # the coefficient and its error ("." for a reference category).
  rows <- Filter(function(f) length(f) >= 7L && identical(f[[2L]], "<-") && f[[7L]] != ".",
                 fields[(start + 1L):(end - 1L)])
  part <- function(i) vapply(rows, `[[`, "", i)
  parameters <- data.frame(
    case = case, parameter = latentgold_name(part(1L), part(3L), part(5L)),
    estimate = as.numeric(part(6L)), se = as.numeric(part(7L)), stringsAsFactors = FALSE)
  stopifnot("the parameters read from the Latent GOLD listing are distinct" =
              !anyDuplicated(parameters$parameter),
            "one row per free parameter of the Latent GOLD listing" =
              nrow(parameters) == fit$n_parameters)
  list(fit = fit, parameters = parameters)
}

latentgold_cases <- c("a", "b", "c", "ug")
latentgold_runs <- lapply(latentgold_cases, latentgold_read)
latentgold <- list(
  fit = do.call(rbind, lapply(latentgold_runs, `[[`, "fit")),
  parameters = do.call(rbind, lapply(latentgold_runs, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generator, generated_at = stamp,
    data = c(lapply(c("a", "b", "c"), case_input), list(input(ug_file))),
    source = paste("equivalence/lta-group-partial/latentgold/*.lst: Latent GOLD 6.1 syntax, a",
                   "dynamic nominal latent variable and a group latent class, 50 start sets,",
                   "tolerance 1e-12, standard (observed information) errors; ug is the data",
                   "of Mplus User's Guide example 10.13, one record per person and occasion")))

write <- function(content, name) {
  jsonlite::write_json(content, file.path(fixture_dir, name), auto_unbox = TRUE, digits = NA,
                       pretty = TRUE, na = "null")
}
write(mplus_ug, "lta-group-constraints-mplus.json")
write(mplus_demo, "lta-group-constraints-mplus-demo.json")
write(latentgold, "lta-group-constraints-latentgold.json")
