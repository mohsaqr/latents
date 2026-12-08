# The data a model was fitted to, kept on the fit as the caller gave it.
#
# The engines keep what they need (codes, centred indicators, a group index).
# The public fitting verbs add the caller's whole data frame when the fit is
# finished, so the columns the model never used -- an outcome, a timestamp, a
# course -- come back with the classes. It is added after the starts have run:
# no worker sends it back. An enumeration grid holds it once and hands it to a
# candidate that is taken out of the grid.

#' Keep the caller's data on a finished fit or grid
#' @param x A fit or a grid.
#' @param data The data frame the caller gave.
#' @return `x` with `data`, which shares memory with the caller's object.
#' @noRd
.latents_keep_data <- function(x, data) {
  stopifnot("`x` must be a list" = is.list(x),
            "`data` must be a data frame" = is.data.frame(data))
  # Last, also on a fit that an inner call already gave its data.
  x[["data"]] <- NULL
  x[["data"]] <- data
  x
}

#' Hand a grid's data to one of its candidates
#' @param fit The candidate, or `NULL` when it could not be fitted.
#' @param grid The grid it came from.
#' @return `fit`, with the grid's data where the grid holds any.
#' @noRd
.latents_give_data <- function(fit, grid) {
  data <- .subset2(grid, "data")
  if (is.null(fit) || is.null(data)) fit else .latents_keep_data(fit, data)
}

#' The data a fit keeps, as a plain data frame
#' @param x A fitted model.
#' @return Every column the caller gave, in input order, marked as the
#'   caller's; `NULL` for a fit saved before the data were kept.
#' @noRd
.latents_fit_data <- function(x) {
  if (is.null(x[["data"]])) return(NULL)
  frame <- as.data.frame(x[["data"]])
  row.names(frame) <- NULL
  .latents_mark_data(frame, names(frame))
}

#' The names a set of class columns has once the fit's labels are in them
#' @param x A fitted model.
#' @param columns Names such as `profile` or `posterior_profile_1`.
#' @return `columns` together with their labelled forms.
#' @noRd
.latents_taken_names <- function(x, columns) {
  union(columns, .latents_wide_names(columns, .latents_labelling(x)))
}

#' The kept data, ready to have the class columns bound to it
#'
#' Data that came out of an earlier model often hold a `profile` column of
#' their own. It is kept, under `profile_data`, rather than lost or refused:
#' the caller did not choose to bring these columns along.
#' @param x A fitted model.
#' @param added Names of the class columns to be bound.
#' @return The data frame, or `NULL` for a fit that keeps none.
#' @noRd
.latents_joinable_data <- function(x, added) {
  frame <- .latents_fit_data(x)
  if (is.null(frame)) return(NULL)
  taken <- .latents_taken_names(x, added)
  clashing <- names(frame) %in% taken
  if (any(clashing)) {
    reserved <- c(taken, names(frame)[!clashing])
    renamed <- make.unique(c(reserved, paste0(names(frame)[clashing], "_data")))
    names(frame)[clashing] <- renamed[-seq_along(reserved)]
  }
  .latents_mark_data(frame, names(frame))
}

#' Mark the columns of a table that are the caller's own
#'
#' The labels of [label_profiles()] are put into a finished table by column
#' name (`class`, `from`, `to`, ...). A column of the caller's data can have
#' such a name and must keep its values.
#' @param frame A data frame.
#' @param columns Names of the caller's columns.
#' @return `frame`, marked; `.latents_relabel()` takes the mark off.
#' @noRd
.latents_mark_data <- function(frame, columns) {
  attr(frame, "latents_data_columns") <- columns
  frame
}

#' Take the mark off a table, or off every table of a list
#' @param result What a table builder returned.
#' @return `result` without the mark.
#' @noRd
.latents_unmark_data <- function(result) {
  if (is.data.frame(result)) {
    if (!is.null(attr(result, "latents_data_columns", exact = TRUE))) {
      attr(result, "latents_data_columns") <- NULL
    }
    return(result)
  }
  if (is.list(result) && !is.object(result)) return(lapply(result, .latents_unmark_data))
  result
}
