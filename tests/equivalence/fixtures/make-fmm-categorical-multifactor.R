# Writes the stored references of test-fmm-categorical-multifactor.R from the
# kit in equivalence/fmm-categorical-multifactor/ (2026-12-23; see its
# README.md) and copies the kit's data to tests/equivalence/data/:
#
#   fixtures/fmm-categorical-multifactor-mplus.json
#     Mplus 9.1.1 (full licence), TYPE = MIXTURE, ALGORITHM = INTEGRATION with
#     adaptive Gauss-Hermite quadrature (15 points a factor with two factors,
#     10 for the mixed indicators, 7 with three factors on the first 3000
#     rows of cfa3), MLR (ML for the case cfa2_varying_ml). Per case: the log
#     likelihood, the number of parameters, every estimate and standard error
#     named as fmm() names it (the class a profile, a variance its logarithm
#     with the delta method's error), and, per distinct response pattern, the
#     class probabilities and the factor scores of SAVEDATA (three decimals).
#   fixtures/fmm-categorical-multifactor-latentgold.json
#     Latent GOLD 6.1 (Cluster model with two or three continuous factors,
#     Gauss-Hermite quadrature at the factors' own distribution: 30 nodes a
#     factor with two factors, 12 with three): the log likelihood, the number
#     of parameters and the parameters in Latent GOLD's order.
#
# The estimates are read from MODEL RESULTS (three decimals) by name and
# taken at full precision from SAVEDATA: RESULTS, where one free parameter
# agrees with both the printed estimate and the printed standard error.
#
# Run from the package root (base R and jsonlite, under two seconds):
#   Rscript tests/equivalence/fixtures/make-fmm-categorical-multifactor.R
kit <- file.path("equivalence", "fmm-categorical-multifactor")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/fmm-categorical-multifactor is present" = dir.exists(kit))

# ---- Mplus -----------------------------------------------------------------

#' MODEL RESULTS of a mixture output, one row per printed parameter
#' @return A data frame: class (0 for the class model), section, with, name,
#'   estimate, se, fixed.
read_results <- function(lines) {
  from <- grep("^MODEL RESULTS", lines)[1L]
  to <- grep("^QUALITY OF NUMERICAL RESULTS|^RESULTS IN PROBABILITY SCALE|^LOGISTIC REGRESSION ODDS",
             lines)
  body <- lines[seq.int(from + 1L, min(to[to > from]) - 1L)]
  state <- list(class = NA_integer_, section = NA_character_, with = NA_character_, rows = list())
  walked <- Reduce(function(state, line) {
    words <- strsplit(trimws(line), "[[:space:]]+")[[1L]]
    if (grepl("^Latent Class [0-9]+", line)) {
      state$class <- as.integer(words[3L])
    } else if (grepl("^Categorical Latent Variables", line)) {
      state$class <- 0L
    } else if (length(words) == 2L && words[2L] %in% c("BY", "WITH", "ON")) {
      state$section <- words[2L]
      state$with <- words[1L]
    } else if (length(words) == 1L && words %in% c("Means", "Thresholds", "Variances", "Intercepts")) {
      state$section <- words
      state$with <- NA_character_
    } else if (length(words) == 5L && !anyNA(suppressWarnings(as.numeric(words[2:5])))) {
      state$rows[[length(state$rows) + 1L]] <- data.frame(
        class = state$class, section = state$section, with = state$with, name = words[1L],
        estimate = as.numeric(words[2L]), se = as.numeric(words[3L]),
        fixed = as.numeric(words[4L]) == 999, stringsAsFactors = FALSE)
    }
    state
  }, body, state)
  do.call(rbind, walked$rows)
}

#' One Mplus case: the output, SAVEDATA: RESULTS and the saved class
#' probabilities and factor scores
#' @param case The case's folder and file name.
#' @param classes The Mplus class that is fmm()'s profile 1, 2: `1:2`, or
#'   `2:1` where the factor means are fixed in Mplus's last class.
#' @param factors Mplus factor names (upper case) to fmm()'s.
read_mplus <- function(case, classes = 1:2) {
  folder <- file.path(kit, "mplus", case)
  lines <- readLines(file.path(folder, paste0(case, ".out")))
  stopifnot("the Mplus run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  number <- function(pattern) {
    as.numeric(sub(".*[[:space:]]", "", trimws(grep(pattern, lines, value = TRUE)[1L])))
  }
  n_parameters <- number("Number of Free Parameters")
  saved <- scan(file.path(folder, paste0(case, ".est")), quiet = TRUE)
  estimates <- saved[seq_len(n_parameters)]
  errors <- saved[n_parameters + seq_len(n_parameters)]
  table <- read_results(lines)
  table <- table[!table$fixed, , drop = FALSE]
  # Full precision: the free parameter both printed numbers round from.
  position <- vapply(seq_len(nrow(table)), function(row) {
    hit <- which(abs(estimates - table$estimate[row]) < 5.1e-4 & abs(errors - table$se[row]) < 5.1e-4)
    stopifnot("every printed parameter is found in SAVEDATA: RESULTS" = length(hit) >= 1L,
              "the parameters a printed row can be are one value" =
                diff(range(estimates[hit])) < 1e-9)
    hit[1L]
  }, integer(1))
  stopifnot("every free parameter is printed" = setequal(position, seq_len(n_parameters)))
  table$estimate <- estimates[position]
  table$se <- errors[position]
  profile <- match(table$class, classes)
  low <- tolower
  cut <- function(name) sub("^.*\\$", "", name)
  item <- function(name) low(sub("\\$.*$", "", name))
  named <- lapply(seq_len(nrow(table)), function(row) {
    entry <- table[row, ]
    value <- entry$estimate
    error <- entry$se
    label <- if (entry$class == 0L) {
      # C#1 is log(p_1 / p_2) in Mplus's order; fmm() reports log(p_2 / p_1).
      sign <- if (identical(classes, 1:2)) -1 else 1
      value <- sign * value
      "logit.profile_2"
    } else if (entry$section == "BY") {
      sprintf("loading.profile_%d.%s.%s", profile[row], low(entry$name), low(entry$with))
    } else if (entry$section == "WITH") {
      pair <- sort(c(low(entry$name), low(entry$with)), decreasing = TRUE)
      sprintf("factor_covariance.profile_%d.%s.%s", profile[row], pair[1L], pair[2L])
    } else if (entry$section == "Thresholds") {
      sprintf("threshold.profile_%d.%s.%s", profile[row], item(entry$name), cut(entry$name))
    } else if (entry$section == "Variances") {
      error <- error / value
      value <- log(value)
      sprintf("log_factor_variance.profile_%d.%s", profile[row], low(entry$name))
    } else if (grepl("^F[0-9]+$", entry$name)) {
      sprintf("factor_mean.profile_%d.%s", profile[row], low(entry$name))
    } else {
      # A count's intercept (printed under Means or Intercepts).
      sprintf("intercept.profile_%d.%s", profile[row], low(entry$name))
    }
    list(label = label, estimate = value, standard_error = error)
  })
  labels <- vapply(named, `[[`, "", "label")
  stopifnot("one value per name" = !anyDuplicated(labels))
  # Saved class probabilities and factor scores, one row per response pattern.
  opened <- grep("Order and format of variables", lines)[1L]
  closed <- grep("Save file format", lines)
  layout <- lines[seq.int(opened + 1L, min(closed[closed > opened]) - 1L)]
  layout <- layout[nzchar(trimws(layout))]
  columns <- vapply(strsplit(trimws(layout), "[[:space:]]+"), `[[`, "", 1L)
  rows <- utils::read.table(file.path(folder, paste0(case, ".cpr")), col.names = columns,
                            na.strings = "*")
  items <- columns[seq_len(which(columns %in% c("F1"))[1L] - 1L)]
  pattern <- do.call(paste, c(lapply(rows[items], function(column) {
    ifelse(is.na(column), "NA", as.character(column))
  }), sep = " "))
  first <- !duplicated(pattern)
  scores <- grep("^F[0-9]+$", columns, value = TRUE)
  observations <- data.frame(pattern = pattern[first],
                             stats::setNames(rows[first, paste0("CPROB", classes)],
                                             paste0("profile_", seq_along(classes))),
                             stats::setNames(rows[first, scores], low(scores)),
                             row.names = NULL)
  list(log_likelihood = number("H0 Value"), n_parameters = n_parameters,
       scaling_correction = number("H0 Scaling Correction Factor"),
       best_replicated = !any(grepl("BEST LOGLIKELIHOOD VALUE WAS NOT REPLICATED", lines)),
       estimates = stats::setNames(lapply(named, `[[`, "estimate"), labels),
       standard_errors = stats::setNames(lapply(named, `[[`, "standard_error"), labels),
       observations = observations[order(observations$pattern), ])
}

# ---- Latent GOLD ------------------------------------------------------------

read_latentgold <- function(name) {
  lines <- readLines(file.path(kit, "latentgold", "returned", paste0(name, "_write.txt")))
  field <- function(label) {
    row <- grep(sprintf(",%s,", label), lines, value = TRUE)[1L]
    as.numeric(utils::tail(strsplit(row, ",")[[1L]], -5L))
  }
  # Latent GOLD writes Latin-1 (the superscript of L squared).
  listing <- readLines(file.path(kit, "latentgold", "returned", paste0(name, ".lst")),
                       encoding = "latin1") |> iconv("latin1", "UTF-8")
  npar <- as.numeric(strsplit(grep("^Number of parameters", listing, value = TRUE)[1L], "\t")[[1L]][2L])
  list(log_likelihood = field("Statistics")[1L], n_parameters = npar,
       parameters = field("Parameters"), standard_errors = field("Parameters-SE"))
}

# ---- write ------------------------------------------------------------------

data_names <- c("cfa2", "cfa3", "mixed2")
data_paths <- file.path("tests", "equivalence", "data",
                        paste0("fmm-categorical-multifactor-", data_names, ".dat"))
invisible(file.copy(file.path(kit, "data", paste0(data_names, ".dat")), data_paths, overwrite = TRUE))
data_paths <- c(data_paths, file.path("tests", "equivalence", "data", "fmm-categorical-ex727.dat"))
provenance <- function(program, version, source) {
  list(program = program, version = version,
       generated_by = "tests/equivalence/fixtures/make-fmm-categorical-multifactor.R",
       generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
       data = lapply(data_paths, function(path) {
         list(path = path, sha256 = unname(tools::sha256sum(path)))
       }), source = source)
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", name),
                       digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null")
}
# The Mplus cases present; `2:1` where Mplus's last class has the fixed means.
mplus_cases <- list(cfa2_equal = list("cfa2-equal"), cfa2_varying = list("cfa2-varying"),
                    cfa2_varying_ml = list("cfa2-varying-ml"), efa2 = list("efa2"),
                    efa2_reference = list("efa2-reference"), rasch2 = list("rasch2"),
                    ex727_two = list("ex727-two"), cfa3_equal_3000 = list("cfa3-equal"),
                    mixed2_means = list("mixed2-means", 2:1))
finished <- vapply(mplus_cases, function(case) {
  file.exists(file.path(kit, "mplus", case[[1L]], paste0(case[[1L]], ".est")))
}, logical(1))
message("Mplus cases without results: ", paste(names(mplus_cases)[!finished], collapse = ", "))
write_fixture(list(
  provenance = provenance("Mplus", "9.1.1 (Mac)",
                          "equivalence/fmm-categorical-multifactor/mplus/<case>/<case>.out, .est and .cpr"),
  cases = lapply(mplus_cases[finished], function(case) do.call(read_mplus, case))),
  "fmm-categorical-multifactor-mplus.json")

lg_cases <- c(cfa2_equal = "lg_cfa2_equal", cfa2_varying = "lg_cfa2_varying", rasch2 = "lg_rasch2",
              cfa3_equal = "lg_cfa3_equal", cfa3_varying = "lg_cfa3_varying")
returned <- file.exists(file.path(kit, "latentgold", "returned", paste0(lg_cases, "_write.txt")))
message("Latent GOLD cases without results: ", paste(names(lg_cases)[!returned], collapse = ", "))
write_fixture(list(
  provenance = provenance("Latent GOLD", "6.1",
                          "equivalence/fmm-categorical-multifactor/latentgold/returned/*_write.txt and *.lst"),
  cases = lapply(lg_cases[returned], read_latentgold)),
  "fmm-categorical-multifactor-latentgold.json")
