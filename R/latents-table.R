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
  class(table) <- c("latents_table",
                    setdiff(class(table), c("latents_table", "latents_result")))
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
    text <- formatC(v, format = "f", digits = decimals)
    # A value that rounds to zero has no sign.
    zero <- grepl("^-0[.]?0*$", text)
    text[zero] <- sub("^-", "", text[zero])
    ifelse(is.na(v), "", text)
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
        fixed(values, spec[["decimals"]] %||% .latents_column_decimals(values))
      }
    },
    share = fixed(values, 3L),
    percent = ifelse(is.na(values), "", sprintf("%.1f%%", 100 * values)),
    p = .latents_format_p(values),
    logical = ifelse(is.na(values), "", ifelse(values, "yes", "no")),
    ci = {
      decimals <- spec[["decimals"]] %||%
        .latents_column_decimals(x[[spec$decimals_from %||% spec$column[1L]]])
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
        if (all(!is.finite(values) | abs(values - round(values)) < 1e-9) &&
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
  display <- attr(x, "display") %||%
    if (inherits(x, "latents_result")) .latents_document_display(x) else
      .latents_default_display(x)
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
  # A table a little too wide closes its gaps before it is split.
  plain <- inherits(x, "latents_result")
  gap <- if (plain && sum(widths + 2L) - 2L > getOption("width") &&
             sum(widths + 1L) - 1L <= getOption("width")) " " else "  "
  block_lines <- function(columns, last) {
    line_of <- function(values) {
      line <- paste(vapply(columns, function(j) pad(values[j], widths[j], right[j]),
                           character(1)), collapse = gap)
      if (plain) sub(" +$", "", line) else line
    }
    body <- vapply(seq_len(nrow(shown)), function(i) {
      line_of(vapply(cells, `[`, character(1), i))
    }, character(1))
    if (last && length(marks) > 0L) body <- paste0(body, utils::head(marks, nrow(shown)))
    c(line_of(labels),
      paste(vapply(widths[columns], function(w) strrep("-", w), character(1)),
            collapse = gap),
      body, if (!last) "")
  }
  blocks <- if (plain && identical(gap, "  ")) {
    # A class or a row number says what the row is, as a text column does.
    names_row <- vapply(display, function(spec) {
      spec$column[1L] %in% c(unlist(.latents_id_columns, use.names = FALSE), .latents_row_columns)
    }, logical(1))
    .latents_column_blocks(widths, right & !names_row, getOption("width"))
  } else list(seq_along(widths))
  # One wide row reads better down the page than in blocks.
  if (length(blocks) > 1L && nrow(frame) == 1L) return(.latents_render_card(x, display))
  c(if (!is.null(title)) c(title, ""),
    unlist(Map(block_lines, blocks, seq_along(blocks) == length(blocks))),
    if (nrow(frame) > n) sprintf("... %d more rows", nrow(frame) - n))
}

#' Integer columns that identify a row, beside the class columns
#' @noRd
.latents_row_columns <- c("unit", "row", "start", "n_classes", "n_profiles",
                          "n_group_classes", "assigned_class", "true_class")

#' The columns of each block of a table wider than the console
#'
#' The leading identifying columns say what a row is; each block repeats them, or
#' the first column alone when they take more than two thirds of the width.
#' @param widths Column widths.
#' @param right Whether each column is a measured number.
#' @param width The console's width.
#' @return A list of column indices, one entry a block.
#' @noRd
.latents_column_blocks <- function(widths, right, width) {
  columns <- seq_along(widths)
  if (sum(widths + 2L) - 2L <= width) return(list(columns))
  keys <- columns[cumsum(right) == 0L]
  if (length(keys) == 0L || length(keys) == length(columns) ||
      sum(widths[keys] + 2L) > 2 * width / 3) keys <- 1L
  room <- width + 2L - sum(widths[keys] + 2L)
  rest <- setdiff(columns, keys)
  # Filled from the left: a column opens a new block when it does not fit.
  filled <- Reduce(function(state, j) {
    size <- widths[[j]] + 2L
    if (state$used > 0L && state$used + size > room) {
      list(used = size, block = state$block + 1L)
    } else {
      list(used = state$used + size, block = state$block)
    }
  }, rest, list(used = 0L, block = 1L), accumulate = TRUE)[-1L]
  unname(lapply(split(rest, vapply(filled, `[[`, numeric(1), "block")),
                function(block) c(keys, block)))
}

#' @noRd
#' @export
print.latents_table <- function(x, n = 20L, html = FALSE, ...) {
  if (isTRUE(html)) return(.latents_show_html(x, if (missing(n)) 100L else n))
  if (nrow(x) == 0L) {
    cat(c(attr(x, "title"), "<no rows>"), sep = "\n")
    return(invisible(x))
  }
  cat(.latents_render(x, n), sep = "\n")
  invisible(x)
}

#' Mark a plain result table, so it prints as a report's table
#'
#' The class has two methods, `print()` and `knit_print()`: the table is a base
#' data frame in every other respect. A list of tables has each of them
#' marked; a `latents_table` has its own print and is kept, and so is a table
#' that carries the caller's columns: their names and values are not the
#' package's to rewrite, not even in print. The class stands behind a more
#' specific one.
#' @param table A data frame, or a list of them.
#' @return `table`, marked.
#' @noRd
.latents_result <- function(table, what = NULL) {
  if (is.data.frame(table)) {
    if (!inherits(table, c("latents_table", "latents_result")) &&
        !any(what %in% c("data", "assignments")) &&
        is.null(attr(table, "latents_data_columns", exact = TRUE))) {
      class(table) <- append(class(table), "latents_result",
                             after = match("data.frame", class(table)) - 1L)
    }
    return(table)
  }
  if (is.list(table) && !is.object(table)) {
    if (is.null(names(table))) return(lapply(table, .latents_result))
    return(Map(.latents_result, table, names(table)))
  }
  table
}

#' A result table as the data frame behind it
#'
#' What the as.data.frame() methods return: every column, unrounded in print.
#' @param table A data frame, or a list of them.
#' @return `table` without the readable print.
#' @noRd
.latents_unrounded <- function(table) {
  if (is.data.frame(table)) {
    class(table) <- setdiff(class(table), "latents_result")
    return(table)
  }
  if (is.list(table) && !is.object(table)) return(lapply(table, .latents_unrounded))
  table
}

#' Column names as a reader says them
#' @param names Column names of a result table.
#' @return Headers.
#' @noRd
.latents_headers <- function(names) {
  known <- c(
    p_value = "p", p_adjusted = "p (adjusted)", standard_error = "SE", se = "SE",
    standard_deviation = "SD", sd = "SD", mean_standard_error = "SE of the mean",
    variance_standard_error = "SE of the variance", log_likelihood = "Log likelihood",
    n = "n", df = "df", icc = "ICC", icc2 = "ICC2",
    aic = "AIC", kic = "KIC", aic3 = "AIC3", bic = "BIC",
    icl_individual = "ICL", sabic = "SABIC", caic = "CAIC",
    awe = "AWE", icl = "ICL", clc = "CLC", or = "Odds ratio", n_assigned = "n assigned",
    display = "Value", status = "State", n_modal = "n (modal)",
    estimated_n = "n (estimated)", effective_n = "Effective n",
    n_missing = "Missing", sd_within = "SD within", sd_between = "SD between",
    profile_entropy = "Entropy", avepp_min = "Lowest AvePP", best_bic = "Lowest BIC",
    group_avepp_min = "Lowest group AvePP")
  spaced <- gsub("_", " ", sub("^bic_", "BIC ", sub("^icl_", "ICL ", sub("^n_", "", names))),
                 fixed = TRUE)
  spaced <- paste0(toupper(substr(spaced, 1L, 1L)), substring(spaced, 2L))
  # A criterion of one level: "SABIC groups".
  spaced <- sub("^(Sabic|Caic|Kic|Awe|Clc|Aic|Aic3)( |$)", "\\U\\1\\E\\2", spaced, perl = TRUE)
  ifelse(names %in% names(known), known[names], spaced)
}

#' The columns of a plain result table worth reading
#'
#' Left out: empty columns; the level beside an outcome that names its class;
#' a test statistic beside its p-value; an adjusted p-value equal to the raw
#' one; the numeric value, the detail and the reference of get_checks(),
#' whose `display` says the result. as.data.frame() has them all.
#' @param x A data frame.
#' @return Column names. The bounds of an interval follow the estimate.
#' @noRd
.latents_shown_columns <- function(x) {
  has <- function(...) all(c(...) %in% names(x))
  empty <- vapply(x, function(values) all(is.na(values) | !nzchar(as.character(values))),
                  logical(1))
  dropped <- c(
    names(x)[empty],
    if (has("outcome", "term", "estimate")) "level",
    if (has("statistic", "p_value", "estimate")) "statistic",
    if (has("p_value", "p_adjusted") &&
        isTRUE(all.equal(x$p_value[!is.na(x$p_adjusted)],
                         x$p_adjusted[!is.na(x$p_adjusted)]))) "p_adjusted",
    if (has("check", "value", "display", "status")) {
      c("domain", "value", "criterion", "detail", "reference")
    })
  columns <- setdiff(names(x), dropped)
  bounds <- c("conf_low", "conf_high")
  if (all(c("estimate", bounds) %in% columns)) {
    others <- setdiff(columns, bounds)
    columns <- append(others, bounds, after = match("estimate", others))
  }
  columns
}

#' Decimals of a column of a plain result table
#'
#' Beside standard errors, the decimals at which the smallest of them keeps a
#' digit. Otherwise the smallest value decides, values that are zero beside
#' the others (a thousandth against a tenth) left aside.
#' @noRd
.latents_result_decimals <- function(values, errors = NULL) {
  if (!is.null(errors) && any(is.finite(errors) & errors > 0)) {
    return(.latents_column_decimals(errors))
  }
  size <- abs(values[is.finite(values)])
  if (length(size) > 0L && max(size) >= 0.1) size <- size[size >= 1e-3]
  if (length(size) > 0L && max(size) < 1 && min(size) >= 0.1) return(3L)
  min(.latents_column_decimals(size), if (length(size) > 0L && max(size) >= 1) 3L else 4L)
}

#' The display plan of a plain result table
#'
#' Its columns worth reading under readable headers, the bounds of an
#' interval in one column after the estimate.
#' @param x A data frame.
#' @return A display plan.
#' @noRd
.latents_document_display <- function(x) {
  columns <- .latents_shown_columns(x)
  plan <- .latents_default_display(x)
  names(plan) <- names(x)
  plan <- plan[columns]
  headers <- stats::setNames(.latents_headers(columns), columns)
  if ("bic_groups" %in% columns && !"bic_individual" %in% columns) headers[["bic_groups"]] <- "BIC"
  errors <- x[["standard_error"]]
  beside <- c("estimate", "conf_low")
  level <- attr(x, "level", exact = TRUE)
  interval <- all(c("conf_low", "conf_high") %in% columns)
  plan <- Map(function(spec, column) {
    if (interval && identical(column, "conf_low")) {
      spec <- .latents_column(
        if (is.numeric(level)) sprintf("%s%% CI", format(100 * level)) else "CI",
        c("conf_low", "conf_high"), "ci")
    } else spec$label <- headers[[column]]
    if (column %in% c("outcome", "component") && identical(spec$format, "text")) {
      spec$format <- "label"
    }
    if (spec$format %in% c("number", "ci")) {
      spec$decimals <- .latents_result_decimals(x[[column]], if (column %in% beside) errors)
    }
    spec
  }, plan, columns)
  unname(if (interval) plan[columns != "conf_high"] else plan)
}

#' @noRd
#' @param n Most rows drawn.
#' @param digits `NULL` for readable decimals, or the significant digits of
#'   the plain data frame's print.
#' @param html `TRUE` opens the table as a page in the viewer or the browser.
#' @export
print.latents_result <- function(x, n = 50L, digits = NULL, html = FALSE, ...) {
  if (isTRUE(html)) return(.latents_show_html(x, if (missing(n)) 100L else n))
  if (!is.null(digits) || nrow(x) == 0L || ncol(x) == 0L) {
    print(as.data.frame(x), digits = digits, ...)
    return(invisible(x))
  }
  cat(.latents_render(x, n), sep = "\n")
  invisible(x)
}

#' A result table as ruled HTML
#' @param pieces What `.latents_document_cells()` returns.
#' @param title The caption, or `NULL`.
#' @return One string.
#' @noRd
.latents_html <- function(pieces, title) {
  escape <- function(text) {
    gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", text, fixed = TRUE), fixed = TRUE),
         fixed = TRUE)
  }
  side <- c(l = "left", c = "center", r = "right")[pieces$align]
  row_of <- function(values, tag) {
    paste0("<tr>", paste0(sprintf("<%s style=\"text-align:%s;\">%s</%s>", tag, side,
                                  escape(values), tag), collapse = ""), "</tr>")
  }
  body <- vapply(seq_len(nrow(pieces$cells)), function(i) {
    row_of(vapply(pieces$cells, `[`, character(1), i), "td")
  }, character(1))
  paste(c(.latents_table_style(), "<div class=\"latents-table\">",
          "<table class=\"latents-table\">",
          if (!is.null(title)) sprintf("<caption>%s</caption>", escape(title)),
          if (!is.null(pieces$labels)) {
            paste0("<thead>", row_of(pieces$labels, "th"), "</thead>")
          },
          "<tbody>", body, "</tbody>", "</table>", "</div>",
          if (pieces$more > 0L) sprintf("<p>%d more rows.</p>", pieces$more)),
        collapse = "\n")
}

#' Open a result table as a page
#' @param x The table.
#' @param n Most rows shown.
#' @return `x`, invisibly.
#' @noRd
.latents_show_html <- function(x, n) {
  if (nrow(x) == 0L || ncol(x) == 0L) return(print(x))
  file <- tempfile("latents-table-", fileext = ".html")
  writeLines(enc2utf8(c(
    "<!DOCTYPE html>", "<html><head><meta charset=\"utf-8\"><title>latents</title></head>",
    "<body style=\"font-family: Georgia, 'Times New Roman', serif; margin: 2em;\">",
    .latents_html(.latents_document_cells(x, n), attr(x, "title")), "</body></html>")),
    file, useBytes = TRUE)
  if (interactive()) (getOption("viewer") %||% utils::browseURL)(file) else
    message("Table written to ", file)
  invisible(x)
}

#' The displayed cells of a result table, for a document
#'
#' The columns, labels and decimals of the printed table. Numbers take a true
#' minus sign, interval bounds lose the padding that aligns them in the
#' console, and the marks of a table (a boundary estimate) are a last column
#' without a header.
#' @param x A `latents_table` or `latents_result` with at least one row.
#' @param n Most rows shown.
#' @return A list: `cells` (a character data frame), `labels` (the headers,
#'   `NULL` for a one-row table shown as label and value), `align` (one of
#'   `"l"`, `"c"`, `"r"` a column) and `more` (the number of rows left out).
#' @noRd
.latents_document_cells <- function(x, n = 100L) {
  display <- attr(x, "display") %||% .latents_document_display(x)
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
  # A class column of names is text, whatever number format its plan gave it.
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
    "div.latents-table { overflow-x: auto; }",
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
#' @param x A `latents_table` or a `latents_result`.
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
  text <- if (identical(format, "html")) {
    .latents_html(pieces, attr(x, "title"))
  } else {
    table <- do.call(knitr::kable, c(
      list(pieces$cells, format, col.names = headers, align = pieces$align,
           caption = attr(x, "title")),
      if (identical(format, "latex")) list(booktabs = TRUE, linesep = "")))
    paste(c(table, if (pieces$more > 0L) c("", sprintf("%d more rows.", pieces$more))),
          collapse = "\n")
  }
  knitr::asis_output(paste0("\n\n", text, "\n\n"))
}

#' @exportS3Method knitr::knit_print
#' @noRd
knit_print.latents_result <- knit_print.latents_table

#' @exportS3Method knitr::knit_print
#' @noRd
knit_print.multilpa_enumeration <- function(x, ...) {
  knitr::knit_print(.latents_result(.multilpa_enumeration_shown(x)), ...)
}

#' @exportS3Method knitr::knit_print
#' @noRd
knit_print.latents_regression_enumeration <- function(x, ...) {
  knitr::knit_print(.latents_result(as.data.frame(x)), ...)
}

#' @exportS3Method knitr::knit_print
#' @noRd
knit_print.latents_transition_enumeration <- knit_print.latents_regression_enumeration

#' @exportS3Method knitr::knit_print
#' @noRd
knit_print.latents_family_enumeration <- knit_print.latents_regression_enumeration

#' @noRd
#' @export
as.data.frame.latents_table <- function(x, row.names = NULL, optional = FALSE, ...) {
  attributes(x)[c("level", "title", "display", "marks", "card")] <- NULL
  class(x) <- setdiff(class(x), c("latents_table", "latents_result"))
  x
}
