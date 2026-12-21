# Readers of a Latent GOLD 6.1 listing (tab-separated, Latin-1), shared by the
# make-*.R generators of the se-identification, bivariate-residuals and
# response-style-latentgold kits. Sourced by those generators; not a test helper.

# The fields of every line of a listing.
lg_fields <- function(path) {
  strsplit(iconv(readLines(path, warn = FALSE), "latin1", "UTF-8"), "\t", fixed = TRUE)
}
lg_first <- function(fields) vapply(fields, \(line) if (length(line)) line[[1L]] else "", character(1))
# The number after a label (the exact first field of its line).
lg_number <- function(fields, label) {
  at <- which(lg_first(fields) == label)
  stopifnot("the listing has the label" = length(at) >= 1L)
  as.numeric(fields[[at[[1L]]]][[2L]])
}
# The lines of the section under a heading (a line holding the heading
# alone), up to the next section.
lg_sections <- c("Parameters", "Paired Comparisons", "Profile", "ProbMeans-Posterior", "Bivariate Residuals",
                 "EstimatedValues-Model", "Iteration Detail", "Classification", "Standard Classification")
lg_section <- function(fields, heading) {
  first <- lg_first(fields)
  alone <- lengths(fields) <= 1L
  start <- which(first == heading & alone)
  stopifnot("the listing has the section" = length(start) >= 1L)
  after <- which(first %in% lg_sections & alone & seq_along(fields) > start[[1L]])
  end <- if (length(after)) after[[1L]] - 1L else length(fields)
  fields[seq(start[[1L]] + 1L, end)]
}
is_number <- function(text) grepl("^-?[0-9]*[.]?[0-9]+(e-?[0-9]+)?$", text)

# The Profile section of a model with one latent variable: class sizes, and
# for every indicator its mean or category probabilities in each class,
# each with its standard error.
lg_profile <- function(fields) {
  section <- lg_section(fields, "Profile")
  header <- section[[2L]]
  classes <- which(is_number(header))
  stopifnot("classes are numbered from 1" = identical(as.integer(header[classes]), seq_along(classes)))
  rows <- section[-(1:2)]
  # The first blank line ends the table.
  ends <- which(lengths(rows) == 0L | vapply(rows, \(row) all(!nzchar(trimws(row))), logical(1)))
  if (length(ends)) rows <- rows[seq_len(ends[[1L]] - 1L)]
  item <- ""
  do.call(rbind, lapply(rows, \(row) {
    if (length(row) < max(classes) + 1L || !is_number(row[[classes[[1L]]]])) {
      item <<- row[[1L]]
      return(NULL)
    }
    label <- row[[1L]]
    data.frame(parameter = if (label == "Size") "share" else if (label == "Mean") "mean" else "probability",
               class = seq_along(classes), indicator = if (label == "Size") NA_character_ else item,
               category = if (label %in% c("Size", "Mean")) NA_character_ else label,
               estimate = as.numeric(row[classes]), se = as.numeric(row[classes + 1L]),
               stringsAsFactors = FALSE)
  }))
}

# The variances and covariances of the Parameters section: one row per class,
# or one with class NA when the classes share it.
lg_spread <- function(fields) {
  section <- lg_section(fields, "Parameters")
  first <- lg_first(section)
  block <- function(heading) {
    start <- which(first == heading)
    if (!length(start)) return(NULL)
    rest <- section[-seq_len(start[[1L]] + 1L)]
    stop_at <- which(lengths(rest) <= 1L)
    if (length(stop_at)) rest <- rest[seq_len(stop_at[[1L]] - 1L)]
    rest
  }
  # A row is: term, (`<->`, the other term,) (`|`, `Class(k)`,) coef, s.e., ...
  row_of <- function(row, parameter) {
    class_at <- grep("^Class\\([0-9]+\\)$", row)
    numbers <- which(is_number(row))
    stopifnot("the row has an estimate and its standard error" = length(numbers) >= 2L,
              "at most one class per row" = length(class_at) <= 1L)
    data.frame(parameter = parameter,
               class = if (length(class_at)) as.integer(gsub("[^0-9]", "", row[[class_at]])) else NA_integer_,
               indicator = row[[1L]], category = if (parameter == "covariance") row[[3L]] else NA_character_,
               estimate = as.numeric(row[[numbers[[1L]]]]), se = as.numeric(row[[numbers[[2L]]]]),
               stringsAsFactors = FALSE)
  }
  rbind(do.call(rbind, lapply(block("Variances"), row_of, parameter = "variance")),
        do.call(rbind, lapply(block("Covariances / Associations"), row_of, parameter = "covariance")))
}

# The lower triangle of the Bivariate Residuals table of the dependent variables.
lg_bivariate <- function(fields) {
  section <- lg_section(fields, "Bivariate Residuals")
  names <- section[[1L]][-1L]
  do.call(rbind, lapply(seq_along(names)[-1L], \(i) {
    data.frame(indicator_1 = names[seq_len(i - 1L)], indicator_2 = names[[i]],
               bvr = as.numeric(section[[i + 1L]][1L + seq_len(i - 1L)]), stringsAsFactors = FALSE)
  }))
}
