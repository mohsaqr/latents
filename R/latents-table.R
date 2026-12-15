# A tidy table that prints like a report.
#
# Result tables stay base data frames: numeric columns, one row per unit,
# usable directly in computation. Only printing differs. A table may carry a
# display plan (which columns to show, under which labels, in which format);
# the printer draws those columns aligned under a ruled header, with human
# labels, a fixed number of decimals per column, intervals as "[low, high]"
# and APA-style p-values. Long tables print their first rows.

#' Mark a data frame as a latents result table
#' @param table A data frame.
#' @param level The confidence level of its intervals, if any.
#' @param title A title printed above the table.
#' @param display A display plan (a list of `.latents_column()`), or `NULL`
#'   to show every column in a default format.
#' @return `table` with class `latents_table` prepended.
#' @noRd
.latents_table <- function(table, level = NULL, title = NULL, display = NULL) {
  stopifnot("a result table must be a data frame" = is.data.frame(table))
  row.names(table) <- NULL
  attr(table, "level") <- level
  attr(table, "title") <- title
  attr(table, "display") <- display
  class(table) <- c("latents_table", setdiff(class(table), "latents_table"))
  table
}

#' One displayed column of a result table
#'
#' @param label The header.
#' @param column The source column, or for `"ci"` the lower and upper bounds.
#' @param format `"text"`, `"label"` (class and term names made readable),
#'   `"number"`, `"share"` (three decimals), `"integer"`, `"ci"`, `"p"`,
#'   `"percent"` or `"logical"`.
#' @param decimals_from For `"ci"`, the column whose decimals the bounds use.
#' @noRd
.latents_column <- function(label, column, format = "number", decimals_from = NULL) {
  list(label = label, column = column, format = format, decimals_from = decimals_from)
}

#' Decimals for a column: two, three or four, so its smallest value keeps a
#' significant digit
#' @noRd
.latents_column_decimals <- function(values) {
  finite <- abs(values[is.finite(values) & values != 0])
  smallest <- if (length(finite) > 0L) min(finite) else NA_real_
  if (!is.finite(smallest) || smallest >= 0.1) return(2L)
  if (smallest >= 0.01) return(3L)
  4L
}

#' Readable class and term names
#' @noRd
.latents_label <- function(values, class_alias = TRUE) {
  stopifnot(is.logical(class_alias), length(class_alias) == 1L, !is.na(class_alias))
  values <- as.character(values)
  # A class logit's intercept within one group class.
  values <- sub("^\\(Intercept\\):group_class_([0-9]+)$", "Intercept, group class \\1",
                values)
  # An ordinal regression's threshold between two categories, "lower|upper".
  values <- sub("^threshold:(.*[|].*)$", "Threshold \\1", values)
  values <- sub("^class_([0-9]+)$", "Class \\1", values)
  values <- sub("^group_class_([0-9]+)$", "Group class \\1", values)
  values <- sub("^profile_([0-9]+)$", "Profile \\1", values)
  values <- gsub("(Intercept)", "Intercept", values, fixed = TRUE)
  values <- gsub(":", " x ", values, fixed = TRUE)
  if (class_alias) values[values %in% c("common", "all")] <- "All classes"
  words <- c(variance = "Variance", sd = "SD", correlation = "Correlation",
             covariance = "Covariance")
  known <- values %in% names(words)
  values[known] <- words[values[known]]
  values
}

#' APA-style p-values: no leading zero, "<.001" below a thousandth
#' @noRd
.latents_format_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "<.001", sub("^0", "", sprintf("%.3f", p))))
}

#' The cells of one displayed column, as text
#' @noRd
.latents_cells <- function(x, spec) {
  values <- x[[spec$column[1L]]]
  # A class column holds names once the fit is labelled (label_profiles()),
  # whatever number format its display plan gave it.
  if (is.character(values) && !spec$format %in% c("text", "label")) {
    return(ifelse(is.na(values), "", values))
  }
  fixed <- function(v, decimals) {
    ifelse(is.na(v), "", formatC(v, format = "f", digits = decimals))
  }
  switch(spec$format,
    text = ifelse(is.na(values), "", as.character(values)),
    label = .latents_label(values, class_alias =
      !spec$column[1L] %in% c("term", "predictor", "indicator")),
    integer = ifelse(is.na(values), "", format(round(values), trim = TRUE)),
    number = {
      finite <- values[is.finite(values)]
      if (length(finite) > 0L && all(abs(finite - round(finite)) < 1e-9)) {
        ifelse(is.na(values), "", format(round(values), trim = TRUE))
      } else {
        fixed(values, .latents_column_decimals(values))
      }
    },
    share = fixed(values, 3L),
    percent = ifelse(is.na(values), "", sprintf("%.1f%%", 100 * values)),
    p = .latents_format_p(values),
    logical = ifelse(is.na(values), "", ifelse(values, "yes", "no")),
    ci = {
      decimals <- .latents_column_decimals(x[[spec$decimals_from %||% spec$column[1L]]])
      low <- fixed(x[[spec$column[1L]]], decimals)
      high <- fixed(x[[spec$column[2L]]], decimals)
      low <- formatC(low, width = max(nchar(low)))
      high <- formatC(high, width = max(nchar(high)))
      ifelse(is.na(x[[spec$column[1L]]]), "", sprintf("[%s, %s]", low, high))
    })
}

#' The display plan of a table without one: every column, by type
#' @noRd
.latents_default_display <- function(x) {
  lapply(names(x), function(name) {
    values <- x[[name]]
    format <- if (is.logical(values)) "logical" else if (is.numeric(values)) {
      if (grepl("(^|_)p_(value|adjusted)$", name)) "p" else
        if (all(is.na(values) | abs(values - round(values)) < 1e-9) &&
            !grepl("share|weight|probability|entropy|posterior", name)) "integer" else
          "number"
    } else "text"
    .latents_column(name, name, format)
  })
}

#' Draw a one-row table as label-value lines
#' @noRd
.latents_render_card <- function(x, display) {
  frame <- as.data.frame(x)
  labels <- vapply(display, `[[`, character(1), "label")
  values <- vapply(display, function(spec) .latents_cells(frame, spec)[1L], character(1))
  # An entry the fit does not have (for example groups of a single-level
  # fit) is left out rather than printed empty.
  labels <- labels[nzchar(values)]
  values <- values[nzchar(values)]
  width <- max(nchar(labels, type = "width"))
  c(if (!is.null(attr(x, "title"))) c(attr(x, "title"), ""),
    sprintf("%s  %s", formatC(labels, width = -width), values))
}

#' Draw a result table as aligned text lines
#' @param x A `latents_table`.
#' @param n Most rows drawn.
#' @return A character vector of lines.
#' @noRd
.latents_render <- function(x, n = 20L) {
  display <- attr(x, "display") %||% .latents_default_display(x)
  if (isTRUE(attr(x, "card")) && nrow(x) == 1L) return(.latents_render_card(x, display))
  marks <- attr(x, "marks")
  title <- attr(x, "title")
  frame <- as.data.frame(x)
  shown <- utils::head(frame, n)
  cells <- lapply(display, function(spec) .latents_cells(shown, spec))
  labels <- vapply(display, `[[`, character(1), "label")
  right <- vapply(display, function(spec) !spec$format %in% c("text", "label"), logical(1))
  widths <- vapply(seq_along(cells), function(j) {
    as.integer(max(nchar(labels[j], type = "width"), nchar(cells[[j]], type = "width"), 1L))
  }, integer(1))
  pad <- function(text, width, align_right) {
    gap <- strrep(" ", pmax(width - nchar(text, type = "width"), 0L))
    if (align_right) paste0(gap, text) else paste0(text, gap)
  }
  line_of <- function(values) {
    paste(vapply(seq_along(values), function(j) pad(values[j], widths[j], right[j]),
                 character(1)), collapse = "  ")
  }
  body <- vapply(seq_len(nrow(shown)), function(i) {
    line_of(vapply(cells, `[`, character(1), i))
  }, character(1))
  if (length(marks) > 0L) body <- paste0(body, utils::head(marks, nrow(shown)))
  c(if (!is.null(title)) c(title, ""),
    line_of(labels),
    paste(vapply(widths, function(w) strrep("-", w), character(1)), collapse = "  "),
    body,
    if (nrow(frame) > n) sprintf("... %d more rows", nrow(frame) - n))
}

#' @noRd
#' @export
print.latents_table <- function(x, n = 20L, ...) {
  if (nrow(x) == 0L) {
    cat(c(attr(x, "title"), "<no rows>"), sep = "\n")
    return(invisible(x))
  }
  cat(.latents_render(x, n), sep = "\n")
  invisible(x)
}

#' The displayed cells of a result table, for a document
#'
#' The columns, labels and decimals of the printed table. Numbers take a true
#' minus sign, interval bounds lose the padding that aligns them in the
#' console, and the marks of a table (a boundary estimate) are a last column
#' without a header.
#' @param x A `latents_table` with at least one row.
#' @param n Most rows shown.
#' @return A list: `cells` (a character data frame), `labels` (the headers,
#'   `NULL` for a one-row table shown as label and value), `align` (one of
#'   `"l"`, `"c"`, `"r"` a column) and `more` (the number of rows left out).
#' @noRd
.latents_document_cells <- function(x, n = 20L) {
  display <- attr(x, "display") %||% .latents_default_display(x)
  marks <- trimws(attr(x, "marks") %||% character())
  frame <- as.data.frame(x)
  shown <- utils::head(frame, n)
  cells <- lapply(display, function(spec) {
    text <- .latents_cells(shown, spec)
    if (spec$format %in% c("text", "label")) return(text)
    numeric <- grepl("^[][0-9.,%< -]*$", text)
    text[numeric] <- gsub("-", "\u2212", gsub(" +", " ", sub("\\[ +", "[", text[numeric])),
                          fixed = TRUE)
    trimws(text)
  })
  labels <- vapply(display, `[[`, character(1), "label")
  formats <- vapply(display, `[[`, character(1), "format")
  if (isTRUE(attr(x, "card")) && nrow(x) == 1L) {
    values <- vapply(cells, `[`, character(1), 1L)
    present <- nzchar(values)
    return(list(cells = data.frame(label = labels[present], value = values[present]),
                labels = NULL, align = c("l", "r"), more = 0L))
  }
  align <- ifelse(formats %in% c("text", "label"), "l", ifelse(formats == "ci", "c", "r"))
  # A class column is text, whatever number format its plan gave it.
  named <- vapply(display, function(spec) is.character(shown[[spec$column[1L]]]), logical(1))
  align[named] <- "l"
  if (any(nzchar(marks))) {
    cells <- c(cells, list(utils::head(marks, nrow(shown))))
    labels <- c(labels, "")
    align <- c(align, "l")
  }
  cells <- stats::setNames(cells, paste0("column_", seq_along(cells)))
  list(cells = as.data.frame(cells, stringsAsFactors = FALSE), labels = labels,
       align = align, more = nrow(frame) - nrow(shown))
}

#' The style of a result table in an HTML document
#'
#' Rules above and below the table and under its header, no vertical lines;
#' font and colours are those of the page.
#' @noRd
.latents_table_style <- function() {
  paste(
    "<style>",
    "table.latents-table { width: auto; max-width: 100%; margin: 1em 0; border-collapse: collapse;",
    "border-top: 2px solid currentColor; border-bottom: 2px solid currentColor;",
    "font-variant-numeric: tabular-nums; }",
    "table.latents-table caption { caption-side: top; text-align: left; font-style: italic;",
    "color: inherit; padding: 0 0 0.5em; }",
    "table.latents-table thead th { font-weight: normal; border: 0;",
    "border-bottom: 1px solid currentColor; }",
    "table.latents-table th, table.latents-table td { padding: 0.3em 0.8em; white-space: nowrap; }",
    "table.latents-table td { border: 0; background: none; }",
    "</style>", sep = "\n")
}

#' A result table in a knitted document
#'
#' A table that a chunk prints is set as a table of the document: ruled HTML,
#' a booktabs table in LaTeX, a Markdown table elsewhere (Word). `print(x)`
#' in the chunk gives the console table.
#' @param x A `latents_table`.
#' @param ... Unused; for the generic.
#' @return Text for knitr to place as it is.
#' @exportS3Method knitr::knit_print
#' @noRd
knit_print.latents_table <- function(x, ...) {
  if (nrow(x) == 0L || ncol(x) == 0L) return(knitr::normal_print(x))
  pieces <- .latents_document_cells(x)
  format <- if (knitr::is_html_output(excludes = c("markdown", "gfm"))) "html" else
    if (knitr::is_latex_output()) "latex" else "pipe"
  headers <- pieces$labels %||% c("", "")
  text <- if (identical(format, "latex")) {
    knitr::kable(pieces$cells, format, col.names = headers, align = pieces$align,
                 caption = attr(x, "title"), booktabs = TRUE, linesep = "")
  } else if (identical(format, "html")) {
    knitr::kable(pieces$cells, format, col.names = headers, align = pieces$align,
                 caption = attr(x, "title"), table.attr = "class=\"latents-table\"")
  } else {
    knitr::kable(pieces$cells, format, col.names = headers, align = pieces$align,
                 caption = attr(x, "title"))
  }
  text <- paste(text, collapse = "\n")
  if (identical(format, "html")) {
    if (is.null(pieces$labels)) text <- sub("(?s) *<thead>.*?</thead>\n?", "", text, perl = TRUE)
    text <- paste(.latents_table_style(), text, sep = "\n")
  }
  knitr::asis_output(paste0("\n\n", text, "\n\n", if (pieces$more > 0L) {
    sprintf("%d more rows.\n\n", pieces$more)
  }))
}

#' @noRd
#' @export
as.data.frame.latents_table <- function(x, row.names = NULL, optional = FALSE, ...) {
  attributes(x)[c("level", "title", "display", "marks", "card")] <- NULL
  class(x) <- setdiff(class(x), "latents_table")
  x
}
