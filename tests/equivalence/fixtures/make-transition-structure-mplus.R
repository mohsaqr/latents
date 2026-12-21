# Writes fixtures/transition-structure-mplus.json, the stored reference of
# test-transition-structure.R, from the Mplus 9.1.1 runs of the kit
# equivalence/transition-structure-references/ (its README.md), and copies
# the kit's data to tests/equivalence/data/:
#
#   fit         case, structure, log likelihood, free parameters
#   parameters  case, kind ("mean", "variance", "initial", "transition"),
#               from (the profile, or the profile moved from), to (the
#               indicator, or the profile moved to or started in), estimate
#               and standard error as printed (NA where Mplus holds the
#               parameter fixed).
#
# Mplus's classes are renumbered by their mean of the first indicator,
# increasing, as the test numbers latents' profiles. Mplus prints the
# probabilities of the first two destinations of each origin and of the
# first two initial profiles; the third is their complement and is not
# stored.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-transition-structure-mplus.R

kit <- file.path("equivalence", "transition-structure-references")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's Mplus outputs are there" = dir.exists(file.path(kit, "mplus")))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
cases <- c(sym_a = "symmetric", tri_a = "tridiagonal", eqm_a = "equal_moves",
           sym_b = "symmetric", tri_b = "tridiagonal", eqm_b = "equal_moves",
           eqm_real = "equal_moves")
data_files <- file.path(data_dir, paste0("transition-structure-", names(cases), ".csv"))
invisible(file.copy(file.path(kit, paste0(names(cases), ".csv")), data_files, overwrite = TRUE))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
carry <- function(values) {
  Reduce(function(previous, current) if (is.na(current)) previous else current,
         values, accumulate = TRUE)
}

mplus_read <- function(case) {
  lines <- readLines(file.path(kit, "mplus", paste0(case, ".out")))
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)),
            "the best log likelihood was replicated" =
              any(grepl("THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)))
  statistic <- function(pattern) {
    as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(case = case, structure = cases[[case]],
                    log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"))
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  # The part of the output a line is in: the first occasion's measurement
  # ("C1"), a later occasion's, the categorical latent variables, or the new
  # parameters of MODEL CONSTRAINT.
  part <- carry(ifelse(grepl("^Parameters for Class-specific Model Parts of", block),
                       sub("^.* of ", "", block),
                       ifelse(grepl("^Categorical Latent Variables", block), "categorical",
                              ifelse(grepl("^New/Additional Parameters", block), "new", NA))))
  class <- carry(ifelse(grepl("^Latent Class C1#[0-9]+$", block),
                        sub("^Latent Class C1#", "", block), NA))
  header <- carry(ifelse(grepl("^ [A-Z][A-Za-z0-9# ]+$", block), trimws(block), NA))
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L & part %in% c("C1", "categorical") &
                  (part == "C1" | grepl("^C2#", header) | header == "Means"))
  field <- function(i) vapply(values[rows], `[[`, "", i)
  label <- field(2L)
  estimate <- as.numeric(field(3L))
  se <- as.numeric(field(4L))
  test <- field(5L)
  head <- header[rows]
  categorical <- part[rows] == "categorical"
  kind <- ifelse(!categorical, sub("s$", "", tolower(head)),
                 ifelse(grepl("ON$", head), "transition", "initial"))
  indicator <- c(A1 = "y1", B1 = "y2")
  origin <- as.integer(ifelse(grepl("^C1#[0-9]+$", label), sub("^C1#", "", label), NA))
  from <- ifelse(kind == "transition", origin,
                 ifelse(kind == "initial", NA_integer_, as.integer(class[rows])))
  to <- ifelse(kind == "transition", sub("^C2#([0-9]+) +ON$", "\\1", head),
               ifelse(kind == "initial", sub("^C1#", "", label), unname(indicator[label])))
  # Mplus's class c is profile rank[c] in the order of the first indicator's mean.
  first_mean <- estimate[kind == "mean" & to == "y1"]
  stopifnot("three classes with a mean of the first indicator" = length(first_mean) == 3L)
  rank <- rank(first_mean)
  numbered <- !is.na(from)
  from[numbered] <- as.integer(rank[from[numbered]])
  of_class <- kind %in% c("transition", "initial")
  to[of_class] <- as.character(as.integer(rank[as.integer(to[of_class])]))
  parameters <- data.frame(
    case = case, kind = kind, from = from, to = to, estimate = estimate,
    # Mplus prints a fixed parameter's error as 0.000 with 999.000 after it.
    se = ifelse(test == "999.000" & se == 0, NA_real_, se), stringsAsFactors = FALSE)
  list(fit = fit, parameters = parameters)
}

mplus_all <- lapply(names(cases), mplus_read)
mplus <- list(
  fit = do.call(rbind, lapply(mplus_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(mplus_all, `[[`, "parameters")),
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-transition-structure-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/transition-structure-references/mplus/*.out: Mplus 9.1.1,",
                   "PARAMETERIZATION = PROBABILITY, the structure in MODEL CONSTRAINT,",
                   "ESTIMATOR = ML with the observed information, STARTS 60 15")))
jsonlite::write_json(mplus, file.path(fixture_dir, "transition-structure-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
