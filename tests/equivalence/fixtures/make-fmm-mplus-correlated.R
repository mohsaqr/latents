# Writes the Mplus 9.1.1 reference of test-fmm-correlated.R from the outputs
# kept in equivalence/fmm-confirm/mplus:
#
#   fixtures/fmm-mplus-correlated.json
#       two classes, two factors named by their indicators, factor variances
#       one and one factor correlation in both classes; ESTIMATOR = ML and MLR.
#       The input texts are stored with the values.
#
# The values are those of SAVEDATA: RESULTS (eight digits), which Mplus writes
# in the order of TECH1 (by class: intercepts, loadings, residual variances,
# factor covariances; then the class logit). Each is checked here against the
# value printed under its name in MODEL RESULTS (three decimals), so a wrong
# order stops the script.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-mplus-correlated.R
suppressPackageStartupMessages(library(MplusAutomation))
stopifnot("run from the package root" = file.exists("DESCRIPTION"))
vars <- paste0("y", 1:6)

# Every parameter printed for one class, named "class kind indicator factor".
printed_table <- function(out) {
  quiet <- utils::capture.output(model <- suppressWarnings(readModels(out, what = "parameters")))
  table <- model$parameters$unstandardized
  table <- table[grepl("^[0-9]+$", table$LatentClass), ]
  header <- table$paramHeader
  term <- tolower(table$param)
  kind <- ifelse(grepl("[.]BY$", header), "loading", ifelse(
    header %in% c("Intercepts", "Means") & !grepl("^f", term), "intercept", ifelse(
      header == "Residual.Variances", "unique", ifelse(
        grepl("[.]WITH$", header) | header == "Variances", "covariance", "factor_mean"))))
  other <- tolower(sub("[.](BY|WITH)$", "", header))
  data.frame(
    key = ifelse(kind == "loading", paste(table$LatentClass, kind, other, term),
                 ifelse(grepl("[.]WITH$", header),
                        paste(table$LatentClass, kind, pmin(other, term), pmax(other, term)),
                        ifelse(kind == "covariance",
                               paste(table$LatentClass, kind, term, term),
                               paste(table$LatentClass, kind, term)))),
    estimate = table$est, se = table$se, stringsAsFactors = FALSE)
}

# The number TECH1 gives each parameter of a class, named as in
# printed_table(). Parameters held equal have one number, and SAVEDATA: RESULTS
# keeps one value for each number.
tech1_numbers <- function(text, class) {
  start <- grep(sprintf("^ +PARAMETER SPECIFICATION FOR LATENT CLASS %d$", class), text)[1L]
  later <- grep("^ +(PARAMETER SPECIFICATION|STARTING VALUES) FOR", text)
  block <- text[(start + 1L):(min(later[later > start]) - 1L)]
  block <- trimws(block[nzchar(trimws(block)) & !grepl("^[ _]+$", block)])
  matrix_name <- block %in% c("NU", "LAMBDA", "THETA", "ALPHA", "BETA", "PSI", "TAU")
  section <- cumsum(matrix_name)
  rows <- lapply(split(block[section > 0L], section[section > 0L]), function(lines) {
    columns <- tolower(strsplit(lines[[2L]], " +")[[1L]])
    do.call(rbind, lapply(strsplit(lines[-(1:2)], " +"), function(cells) {
      vector <- length(cells) == length(columns) && !grepl("[^0-9]", cells[[1L]])
      numbers <- as.integer(if (vector) cells else cells[-1L])
      data.frame(matrix = lines[[1L]], row = if (vector) NA_character_ else tolower(cells[[1L]]),
                 column = columns[seq_along(numbers)], number = numbers)
    }))
  })
  rows <- do.call(rbind, rows)
  rows <- rows[rows$number > 0L, ]
  key <- with(rows, ifelse(matrix == "NU", paste(class, "intercept", column), ifelse(
    matrix == "LAMBDA", paste(class, "loading", column, row), ifelse(
      matrix == "THETA", paste(class, "unique", column), ifelse(
        matrix == "PSI", paste(class, "covariance", pmin(row, column), pmax(row, column)),
        paste(class, "factor_mean", column))))))
  stats::setNames(rows$number, key)
}

read_run <- function(folder, run) {
  out <- file.path(folder, paste0(run, ".out"))
  text <- readLines(out, warn = FALSE)
  stopifnot("the run ended normally" =
              any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", text)))
  saved <- scan(file.path(folder, paste0(run, "-results.dat")), quiet = TRUE)
  printed <- printed_table(out)
  free <- printed[printed$se > 0, ]
  number <- function(label) {
    line <- grep(label, text, value = TRUE)
    if (length(line)) as.numeric(sub("^.* ", "", trimws(line[[1L]]))) else NA_real_
  }
  places <- c(tech1_numbers(text, 1L), tech1_numbers(text, 2L))
  keys <- names(places)
  if (!setequal(keys, free$key)) {
    stop(run, ": in TECH1 only: ", toString(setdiff(keys, free$key)), "; in MODEL RESULTS only: ",
         toString(setdiff(free$key, keys)))
  }
  # After the classes' parameters: the class logit, then any NEW() parameter.
  n <- max(places) + 1L + sum(grepl("^ *NEW\\(", text))
  estimate <- saved[c(places, max(places) + 1L)]
  se <- saved[n + c(places, max(places) + 1L)]
  at <- match(keys, free$key)
  stopifnot(
    "the saved estimates are the printed ones" =
      all(abs(estimate[seq_along(keys)] - free$estimate[at]) < 6e-4),
    "the saved errors are the printed ones" =
      all(abs(se[seq_along(keys)] - free$se[at]) < 6e-4))
  value <- number("^ +H0 Value")
  saved_value <- saved[which(abs(saved - value) < 6e-3 & abs(saved) > 100)[1L]]
  list(fit = data.frame(run = run, log_likelihood = saved_value, printed = value,
                        n_parameters = as.integer(number("Number of Free Parameters")),
                        scaling_correction = number("H0 Scaling Correction Factor")),
       parameters = data.frame(run = run, key = c(keys, "logit"), estimate = estimate, se = se))
}

data_entry <- function(paths) lapply(paths, function(path) {
  list(path = path, sha256 = unname(tools::sha256sum(path)))
})
write_runs <- function(folder, runs, data, name) {
  read <- lapply(runs, function(run) read_run(folder, run))
  content <- list(
    fit = do.call(rbind, lapply(read, `[[`, "fit")),
    parameters = do.call(rbind, lapply(read, `[[`, "parameters")),
    inputs = lapply(stats::setNames(runs, runs), function(run) {
      # The input as the output repeats it: what was run.
      text <- readLines(file.path(folder, paste0(run, ".out")), warn = FALSE)
      echo <- text[seq(grep("^INPUT INSTRUCTIONS", text)[1L] + 1L,
                       grep("^(INPUT READING TERMINATED|\\*\\*\\* WARNING)", text)[1L] - 1L)]
      trimws(echo[nzchar(trimws(echo))])
    }),
    provenance = list(program = "Mplus", version = "9.1.1",
                      generated_by = "tests/equivalence/fixtures/make-fmm-mplus-correlated.R",
                      generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                      data = data_entry(data), source = paste0(folder, " (*.inp, *.out)")))
  jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", name),
                       auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
  print(content$fit, digits = 12)
}

write_runs(file.path("equivalence", "fmm-confirm", "mplus"),
           c("correlated-unit-ml", "correlated-unit-mlr"),
           file.path("tests", "equivalence", "data", "fmm-correlated.csv"),
           "fmm-mplus-correlated.json")
