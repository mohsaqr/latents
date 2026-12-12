# Writes fixtures/fmm-structural-latentgold.json, a stored reference of
# test-fmm-structural.R, from the Latent GOLD 6.1 runs of the
# m5-structural-fmm kit (equivalence/m5-structural-fmm/latentgold/: syntax,
# run.sh, and returned/ with the listings, the written estimates and the
# classification files). The models are those of the Mplus fixture, on the
# same data, with Latent GOLD's last class as the reference
# (`parameters=last`):
#
#   m1     Cluster <- 1 + x1 + x2
#   m2     Cluster <- 1 + x1; F1 <- Cluster + x1 + x2; y3 <- 1 + F1 + x2
#   m3     m2 with `x1 | Cluster` and `x2 | Cluster`
#   ex720  F2 <- Cluster + F1 | Cluster (User's Guide example 7.20)
#
# Each model was run with `standarderrors=numerical` (the observed
# information, differenced). Per model: `log_likelihood` and `n_parameters`,
# `parameters` (one row per free printed parameter: `key`, as the listing
# writes the term; `class`, when the term is of one class; `estimate`,
# `se_numerical`) and `scores` (the first 200 rows of the classification
# file: factor scores and class probabilities, six significant digits).
# (The kit also holds runs with `standarderrors=standard` and `=robust`:
# the same estimates; their errors are not the ones compared.)
#
# The listing prints four decimals; the log likelihood is read from the
# written file (`write=`), at full precision. (The written parameters are in
# Latent GOLD's internal coding, which is not the printed one for a factor
# regressed on a factor, and are not used.) With `parameters=last` the rows
# of the last class are zero by the coding; they are not stored.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-structural-latentgold.R

kit <- file.path("equivalence", "m5-structural-fmm", "latentgold", "returned")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit is restored" = dir.exists(kit))
models <- c("m1", "m2", "m3", "ex720")

# The numbers of one output of a written file.
written <- function(run, output) {
  lines <- readLines(file.path(kit, paste0(run, "_write.txt")), warn = FALSE)
  fields <- strsplit(lines, ",", fixed = TRUE)
  found <- Filter(function(row) length(row) > 4L && identical(row[[5L]], output), fields)
  stopifnot("one output of that name" = length(found) == 1L)
  as.numeric(found[[1L]][-(1:5)])
}

# The printed parameter rows of a listing: term, class, estimate, error.
printed <- function(run) {
  lines <- readLines(file.path(kit, paste0(run, ".lst")), warn = FALSE, encoding = "latin1")
  lines <- iconv(lines, "latin1", "UTF-8")
  first <- which(startsWith(lines, "Regression Parameters"))[1L]
  second <- which(startsWith(lines, "Variances"))
  second <- second[second > first][1L]
  last <- which(startsWith(lines, "Variances / Covariances continuous latent"))[1L]
  read_rows <- function(range, labels) {
    rows <- lapply(strsplit(lines[range], "\t", fixed = TRUE), function(fields) {
      if (length(fields) <= labels || identical(fields[[1L]], "term") || !nzchar(fields[[1L]])) {
        return(NULL)
      }
      rest <- fields[-seq_len(labels)]
      rest <- rest[nzchar(rest)]
      condition <- if (identical(rest[1L], "|")) rest[2L] else NA_character_
      if (!is.na(condition)) rest <- rest[-(1:2)]
      data.frame(outcome = fields[[1L]], term = if (labels == 3L) fields[[3L]] else NA_character_,
                 condition = condition, estimate = rest[1L], se = rest[2L],
                 stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
  }
  rows <- rbind(read_rows(seq(first + 1L, second - 1L), 3L),
                read_rows(seq(second + 1L, last - 1L), 1L))
  # A fixed row prints "." for its error.
  rows <- rows[rows$se != ".", ]
  # The reference class of a class effect: zero by the coding (printed with
  # an error when the internal coding is another one).
  n_classes <- max(as.integer(unlist(regmatches(
    lines, gregexpr("(?<=Cluster\\()[0-9]+(?=\\))", lines, perl = TRUE)))))
  reference <- sprintf("Cluster(%d)", n_classes)
  rows <- rows[!(rows$term %in% reference & is.na(rows$condition)) &
                 !startsWith(rows$outcome, reference), ]
  class_of <- function(text) {
    found <- regmatches(text, regexpr("(?<=Cluster\\()[0-9]+(?=\\))", text, perl = TRUE))
    result <- rep(NA_integer_, length(text))
    result[grepl("Cluster\\([0-9]+\\)", text)] <- as.integer(found)
    result
  }
  class <- class_of(rows$outcome)
  class[is.na(class)] <- class_of(rows$term)[is.na(class)]
  class[is.na(class)] <- class_of(rows$condition)[is.na(class)]
  strip <- function(text) sub("\\([0-9]+\\)", "", text)
  data.frame(key = ifelse(is.na(rows$term), paste("variance", rows$outcome),
                          paste(strip(rows$outcome), "<-", strip(rows$term))),
             class = class, estimate = as.numeric(rows$estimate), se = as.numeric(rows$se),
             stringsAsFactors = FALSE)
}

read_model <- function(model) {
  numerical <- printed(paste0(model, "_numerical"))
  scores <- utils::read.delim(file.path(kit, paste0(model, "_numerical_scores.txt")),
                              check.names = FALSE)
  keep <- grep("^(id|F[0-9]+|Cluster#[0-9]+)$", names(scores), value = TRUE)
  statistics <- written(paste0(model, "_numerical"), "Statistics")
  list(model = model,
       log_likelihood = statistics[[1L]],
       n_parameters = nrow(numerical),
       parameters = data.frame(key = numerical$key, class = numerical$class,
                               estimate = numerical$estimate, se_numerical = numerical$se,
                               stringsAsFactors = FALSE),
       scores = scores[seq_len(200L), keep])
}

data_files <- c(mimic = "fmm-structural-mimic.csv", ex720 = "fmm-structural-ex7.20.csv")
fixture <- list(
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-fmm-structural-latentgold.R",
    generated_at = "2026-12-12",
    data = paste(
      "mimic: simulated by equivalence/m5-structural-fmm/make-data.R (seed 20261212);",
      "ex7.20: the data of Mplus User's Guide example 7.20 (statmodel.com)."),
    data_files = lapply(data_files, function(file) {
      path <- file.path("tests", "equivalence", "data", file)
      list(path = path, sha256 = unname(tools::sha256sum(path)))
    }),
    inputs = "equivalence/m5-structural-fmm/latentgold/{m1,m2,m3,ex720}_numerical.lgs"),
  models = stats::setNames(lapply(models, read_model), models))
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "fmm-structural-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
