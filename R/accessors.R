#' @noRd
#' @export
as.data.frame.multilpa <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be an object of class `multilpa`" =
              inherits(x, "multilpa"))
  .multilpa_coerce(x, row.names, list(...))
}

#' Every observation with the class it was assigned to
#'
#' The join the caller would otherwise write by hand. Comparing an assignment
#' with anything else -- a known label, an outcome, a covariate -- means putting
#' them in the same row, and doing that with two separate objects silently
#' assumes they share an order. Here the alignment is the verb's, not the
#' reader's, and every column of `data` that the fit can recognise is checked
#' against what the fit holds for that row.
#'
#' Documented on `?get_results`, which is where a caller reaches this table from,
#' including the recovery cross-tabulation `truth` returns and the rule that
#' pairs each truth column with the level it describes.
#'
#' @param x A fitted model of this package.
#' @param data A data frame with one row per observation of the fit, in the
#'   order it was fitted in, or `NULL` for the data the fit keeps (for a fit
#'   saved before 1.4.28, the columns it can rebuild).
#' @param truth Column names of `data` holding known labels, or `NULL`.
#' @return A base `data.frame`: one row per observation, or, with `truth`, one
#'   row per class and truth value.
#' @noRd
.multilpa_assignments <- function(x, data = NULL, truth = NULL) {
  .latents_require_fit(x)
  if (!is.null(data) || is.null(x[["data"]])) {
    frame <- .multilpa_resolve_data(x, data)
    .multilpa_check_row_count(x, frame)
    .multilpa_check_alignment(x, frame)
  } else frame <- NULL
  # A noise component is one more class: profile 0, as mclust numbers it, with
  # its own posterior column.
  class_posteriors <- .multilpa_reported_posteriors(x)
  posteriors <- as.data.frame(unname(class_posteriors))
  names(posteriors) <- c(sprintf("posterior_profile_%d", seq_len(x$n_profiles)),
                         if (isTRUE(x$noise)) "posterior_noise")
  # How much of this row's membership the modal profile did not account for.
  # Modal assignment throws it away, so the table that reports the assignment
  # reports what reporting it cost.
  # A posterior that rounds to 1 + 2e-16 would otherwise report a negative
  # uncertainty; the estimates themselves are left as computed.
  uncertainty <- pmax(1 - apply(class_posteriors, 1L, max), 0)
  labels <- data.frame(profile = x$subject_profiles)
  labels$profile[!.multilpa_reported_rows(x)] <- NA_integer_
  # A single-level fit has one group class that every row belongs to, so the
  # column would say nothing.
  if (!is.null(x$group_classes) && !isTRUE(x$single_level)) {
    labels$group_class <- x$group_classes[x$group_index]
    labels$group_class[!.multilpa_reported_groups(x)[x$group_index]] <- NA_integer_
  }
  added <- cbind(labels, uncertainty = uncertainty, posteriors)
  # Without `data`, the data frame the fit keeps, with all its columns.
  frame <- frame %||% .latents_joinable_data(x, names(added))
  clashes <- intersect(names(frame), .latents_taken_names(x, names(added)))
  if (length(clashes) > 0L) {
    stop(errorCondition(sprintf(
      "`data` already has a column named %s, which the assignments would overwrite.",
      paste(sprintf("`%s`", clashes), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  result <- cbind(frame, added)
  row.names(result) <- NULL
  if (is.null(truth)) return(.latents_mark_data(result, names(frame)))
  .multilpa_recovery_frame(result, truth, x)
}

#' Cross-tabulate the model's labels against known ones
#'
#' The recovery check, as a table rather than as a ritual the reader assembles
#' from an assignment frame and `xtabs()`.
#'
#' @param joined The per-observation frame, already aligned and joined.
#' @param truth Column names of `joined` holding known labels.
#' @param x The fit, for its group index and whether it has group classes.
#' @return One row per class and truth value.
#' @noRd
.multilpa_recovery_frame <- function(joined, truth, x) {
  stopifnot(
    "`truth` must be a character vector of column names" =
      is.character(truth) && length(truth) > 0L && !anyNA(truth),
    "`truth` must not be duplicated" = !anyDuplicated(truth))
  absent <- setdiff(truth, names(joined))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf(
      "`truth` names %s, which `data` has not.",
      paste(sprintf("`%s`", absent), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  assignment_columns <- intersect(c("profile", "group_class"), truth)
  if (length(assignment_columns) > 0L) {
    stop(errorCondition(sprintf(
      "`truth` names %s, which is the model's own label, not a known one.",
      paste(sprintf("`%s`", assignment_columns), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  rows <- lapply(truth, .multilpa_recovery_rows, joined = joined, x = x)
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

#' One truth column cross-tabulated against the level it describes
#' @param name The truth column's name.
#' @param joined The per-observation frame.
#' @param x The fit.
#' @return One row per class and truth value.
#' @noRd
.multilpa_recovery_rows <- function(name, joined, x) {
  values <- joined[[name]]
  # Which level a truth column describes is read off the data, not guessed: a
  # column taking one value within every group is a property of the group, and
  # one that varies inside any group cannot be.
  #
  # That reading needs groups with something inside them. Where every group
  # holds one observation -- an `id = NULL` fit, or a two-level fit with no
  # repeated units -- "constant within group" is true of every column by
  # construction, and the test would send every truth column to the group level
  # and cross-tabulate it against a group class that is the same for all of
  # them. There is no group-level question to ask of singleton groups, so the
  # answer is the profile.
  #
  # The sizes are counted from the group index every fit carries: a covariate
  # fit stores no `group_sizes`, and `max()` of that absent field sent every
  # group-level truth to the profile comparison.
  grouped <- !is.null(x$group_classes) &&
    max(tabulate(x$group_index)) > 1L &&
    .multilpa_constant_within(values, x$group_index)
  assignment <- if (grouped) "group_class" else "profile"
  # A group-level truth labels groups, not the observations inside them.
  # Counting every row would give larger groups more weight in recovery.
  units <- if (grouped) !duplicated(x$group_index) else
    rep(TRUE, length(values))
  values <- values[units]
  assigned <- joined[[assignment]][units]
  # `useNA = "ifany"` so a missing label is a visible value rather than a row
  # that quietly leaves the table.
  tabulation <- table(class = assigned, value = values, useNA = "ifany")
  # Factors may retain unused levels. They have no units and hence no
  # defined within-truth proportion; only observed truth values are rows.
  tabulation <- tabulation[, colSums(tabulation) > 0L, drop = FALSE]
  counts <- as.data.frame(tabulation, responseName = "n",
                          stringsAsFactors = FALSE)
  data.frame(
    assignment = assignment,
    class = as.integer(counts$class),
    truth = name,
    value = counts$value,
    n = counts$n,
    # Within a truth value, so the column reads as the share of the units
    # carrying that label which the model put in each class.
    proportion = as.vector(sweep(tabulation, 2L, colSums(tabulation), "/")),
    row.names = NULL, stringsAsFactors = FALSE)
}

#' Does a column take one value within every group?
#' @param values The column.
#' @param group_index One group index per observation.
#' @return A single logical.
#' @noRd
.multilpa_constant_within <- function(values, group_index) {
  distinct <- tapply(as.character(values), group_index,
                     function(within) length(unique(within)))
  all(distinct == 1L)
}

#' The columns of the original data the model was fitted to
#'
#' Rebuilt from what the fit already carries rather than stored a second time:
#' the continuous indicators are kept in `indicator_data` as the model saw
#' them, with centring offsets and input storage types recorded. Categorical
#' indicators are codes in `categorical_data` with one original typed value
#' per code. The identifier is `group_values[group_index]` and the occasion is
#' `time_values`. Continuous values restored after centring agree to floating-
#' point precision; other columns retain their input types. An inference verb
#' therefore no longer has to ask for data the fit already holds.
#'
#' This is the model's own view of the data, which refits and bootstrap draws
#' use. The caller's whole data frame is `x$data` (R/fit-data.R), and that is
#' what `get_results(x, "data")` returns.
#'
#' @param x A fitted model of this package.
#' @return A base `data.frame`, one row per observation in input order, with the
#'   identifier, the occasion where there is one, and the indicators under their
#'   original names and in their original order.
#' @noRd
.multilpa_model_frame <- function(x) {
  if (is.null(x$indicator_data) && is.null(x$categorical_data) &&
      is.null(x$extra_data)) {
    stop(errorCondition(
      "This fit carries no indicator data, so the data it was fitted to cannot be rebuilt.",
      class = "latents_incomplete_fit", call = NULL))
  }
  columns <- list()
  columns[[x$id]] <- x$group_values[x$group_index]
  if (!is.null(x$time) && !is.null(x$time_values)) columns[[x$time]] <- x$time_values
  # The scaled weights, which a refit scales again to the same values.
  if (!is.null(x$weights)) {
    columns[[x$weights]] <- unname(x$sampling_weights)[x$group_index]
  }
  raw <- .multilpa_uncentered_indicators(x)
  continuous <- if (is.null(raw)) list() else
    stats::setNames(lapply(colnames(raw), function(name) {
      value <- raw[, name]
      # Combining integer and double indicators in a matrix promotes the
      # integers to doubles. Put the supplied type back in the data table;
      # rounding first removes centring's floating-point residue.
      if (identical(x$continuous_types[[name]], "integer")) {
        as.integer(round(value))
      } else value
    }),
                    colnames(raw))
  categorical <- if (is.null(x$categorical_data)) list() else
    stats::setNames(lapply(colnames(x$categorical_data), function(name) {
      original_values <- x$categorical_values[[name]]
      if (!is.null(original_values)) {
        # Half-observed rows of a joined pair keep their observed item.
        value <- .latents_restore_partial(original_values[x$categorical_data[, name]],
                                          x$categorical_data, name)
        value <- .multilpa_restore_excluded(value, original_values)
        pair <- x$local_dependence
        joined <- match(name, pair$name)
        # Older saved fits recorded the pair on the fit, not its typed values.
        attr(value, "latents_pair") <- if (!is.na(joined))
          c(pair$item_1[joined], pair$item_2[joined]) else
            attr(original_values, "latents_pair", exact = TRUE)
        # The classes in which a class-restricted pair is independent.
        if (!is.na(joined) && .latents_pairs_restricted(pair) &&
            length(pair$independent[[joined]]) > 0L) {
          attr(value, "latents_independent") <- pair$independent[[joined]]
        }
        return(value)
      }
      # Fits saved before typed category values were retained still expose
      # their labels, even though their original storage class is unknown.
      levels_for <- x$categorical_levels[[name]]
      if (is.null(levels_for)) x$categorical_data[, name] else
        levels_for[x$categorical_data[, name]]
    }), colnames(x$categorical_data))
  indicators <- c(continuous, categorical, .latents_draw_extra_columns(x$extra_data))
  # Back in the order the caller named them, not the order the model stored them.
  ordered <- x$vars[x$vars %in% names(indicators)]
  # The covariates of direct effects are part of the measurement model, so the
  # rebuilt data carry them after the indicators.
  covariates <- .latents_direct_covariate_frame(x$extra_data)
  frame <- c(columns, indicators[ordered],
             if (!is.null(covariates)) as.list(covariates))
  as.data.frame(frame, stringsAsFactors = FALSE, check.names = FALSE)
}

#' The data a verb should use, given what the caller supplied
#'
#' `NULL` means the fit's own columns. Anything else is used as given, so the
#' verbs that need a column the model never saw keep working unchanged.
#'
#' @param x A fitted model of this package.
#' @param data The caller's `data`, possibly `NULL`.
#' @return A base `data.frame`.
#' @noRd
.multilpa_resolve_data <- function(x, data) {
  if (is.null(data)) return(.multilpa_model_frame(x))
  .latents_check_data_frame(data)
  # The caller's own data holds the paired items; the fit, their joint ones.
  if (!is.null(x$local_dependence)) data <- .latents_join_pairs(data, x$local_dependence, rebuild_existing = TRUE)
  # A single-level fit numbered its rows itself; the caller's frame lacks that
  # column, and a refit by `id` would otherwise find no unit to nest in.
  .multilpa_number_single_level(x, data)
}

#' Do two vectors hold the same values in the same positions
#'
#' Numbers are compared exactly after normalizing their storage mode, so a
#' large origin cannot hide a changed observation; everything else is compared
#' as text, which is what makes an identifier stored as a factor and supplied as
#' a character vector the same identifier.
#'
#' @param supplied The caller's column.
#' @param stored What the fit holds for those rows.
#' @return `TRUE` when the two agree position by position, `FALSE` otherwise.
#' @noRd
.multilpa_same_values <- function(supplied, stored) {
  if (length(supplied) != length(stored)) return(FALSE)
  absent <- unname(is.na(stored))
  if (!identical(unname(is.na(supplied)), absent)) return(FALSE)
  observed <- !absent
  if (is.numeric(stored) && is.numeric(supplied)) {
    return(isTRUE(all.equal(as.numeric(supplied[observed]),
                            as.numeric(stored[observed]), tolerance = 0)))
  }
  if (xor(is.numeric(stored), is.numeric(supplied))) {
    numeric_values <- if (is.numeric(stored)) stored[observed] else supplied[observed]
    # Native numeric IDs can differ below their default printed precision.
    # A conversion that merges two IDs cannot establish row/group identity.
    if (anyDuplicated(as.character(unique(numeric_values)))) return(FALSE)
  }
  identical(as.character(supplied[observed]), as.character(stored[observed]))
}

#' Recognize exact values or their ordinary CSV serialization for alignment
#' @param supplied,stored Columns compared only to establish their row order.
#' @return One logical value. Objective-data checks use the exact helper.
#' @noRd
.multilpa_alignment_values <- function(supplied, stored) {
  if (.multilpa_same_values(supplied, stored)) return(TRUE)
  if (!is.numeric(supplied) || !is.numeric(stored) || length(supplied) != length(stored) ||
      !identical(unname(is.na(supplied)), unname(is.na(stored)))) return(FALSE)
  observed <- !is.na(stored)
  original <- as.numeric(stored[observed])
  # Use R's actual decimal encoding: at rounding ties it can differ from
  # libc's sprintf(). This fallback recognizes a write.csv() round trip
  # without a relative band that grows with the indicator's origin.
  encoded <- character()
  connection <- textConnection("encoded", "w", local = TRUE)
  tryCatch(utils::write.table(data.frame(value = original), connection,
                              row.names = FALSE, col.names = FALSE, quote = FALSE),
            finally = close(connection))
  serialized <- as.numeric(encoded)
  if (anyDuplicated(serialized[!duplicated(original)])) return(FALSE)
  identical(as.numeric(supplied[observed]), serialized)
}

#' Recognize a CSV round trip of indicator values the fit only reconstructs
#'
#' A centred or scaled fit stores the transformed values, and adding the
#' person offset back rounds once more, so for a value near zero the
#' reconstruction can differ from the original in its fifteenth significant
#' digit and its CSV text no longer matches. Each supplied value is accepted
#' when it lies within the two known errors of the original: half a unit in
#' the fifteenth significant digit (the precision `write.csv()` keeps) and the
#' rounding of the reconstruction (the value is `c s + o`), at most `4 eps (|r| + |o|)`.
#' This is an alignment check only; objective-data checks stay exact.
#'
#' @param x A fitted model of this package.
#' @param name One continuous indicator.
#' @param supplied,reconstructed The supplied column and the reconstruction.
#' @return One logical value.
#' @noRd
.multilpa_reconstructed_csv_values <- function(x, name, supplied, reconstructed) {
  offsets <- x$centering_offsets
  if (is.null(offsets) && is.null(x$scaling_factors)) return(FALSE)
  if (!is.numeric(supplied) || length(supplied) != length(reconstructed) ||
      !identical(unname(is.na(supplied)), unname(is.na(reconstructed)))) return(FALSE)
  offset <- if (is.null(offsets)) rep(0, length(reconstructed)) else
    if (nrow(offsets) == 1L) rep(offsets[1L, name], length(reconstructed)) else
      offsets[x$group_index, name]
  observed <- !is.na(reconstructed)
  value <- abs(reconstructed[observed])
  digit <- 10^(floor(log10(pmax(value, .Machine$double.xmin))) - 14)
  bound <- 0.5 * digit + 4 * .Machine$double.eps * (value + abs(offset[observed]))
  all(abs(supplied[observed] - reconstructed[observed]) <= bound)
}

#' Does a supplied column reproduce one of the fit's continuous indicators?
#'
#' The one identity rule for a supplied indicator column, shared by the
#' row-order check and by the verbs that evaluate the likelihood on `data`
#' (`parameter_inference()` and its bootstrap), so a frame one verb accepts is
#' accepted by all (review 2026-10-26 round 2, INF-3). A column reproduces the
#' indicator when the fit's own transform maps it exactly onto the stored
#' fitting values, when it is the exact or `write.csv()`-serialized original,
#' or, for a centred or scaled fit, when it lies within the precision of that
#' serialization of the reconstructed original
#' (`.multilpa_reconstructed_csv_values()`). A value changed by more than half
#' a unit in its fifteenth significant digit is not reproduced. A verb that
#' accepts the column evaluates the likelihood on the stored values, so
#' accepting a serialized copy changes no number.
#'
#' @param x A fitted model of this package with `indicator_data`.
#' @param name One continuous indicator.
#' @param supplied The supplied column.
#' @param reconstructed `.multilpa_uncentered_indicators(x)`, passed in so a
#'   caller checking several columns reconstructs once.
#' @return A single logical.
#' @noRd
.multilpa_indicator_reproduced <- function(x, name, supplied,
                                           reconstructed = .multilpa_uncentered_indicators(x)) {
  if (!is.numeric(supplied) || length(supplied) != nrow(x$indicator_data)) return(FALSE)
  # Reapply the recorded transform: undoing it can introduce a rounding
  # difference even for the original data. Forward transforms compare the
  # same arithmetic to the stored fitting matrix, with exact value checks.
  transformed <- .multilpa_center_like(x, matrix(supplied, ncol = 1L,
                                                 dimnames = list(NULL, name)))
  .multilpa_same_values(transformed[, name], x$indicator_data[, name]) ||
    .multilpa_alignment_values(supplied, reconstructed[, name]) ||
    .multilpa_reconstructed_csv_values(x, name, supplied, reconstructed[, name])
}

#' Refuse data with a different number of rows from the fit
#'
#' Every verb that reads `data` alongside a fit's posteriors pairs them row by
#' row, so a different row count is the first way data can fail to reproduce
#' the fit, and it is reported with the same class as the others.
#'
#' @param x A fitted model of this package.
#' @param data The frame supplied with it.
#' @return `NULL`, invisibly; raises `latents_bad_inference_data` otherwise.
#' @noRd
.multilpa_check_row_count <- function(x, data) {
  if (!identical(as.integer(NROW(data)), as.integer(x$n_observations))) {
    stop(errorCondition(sprintf(
      "`data` must have one row per observation of the fit: %d rows supplied, %d expected.",
      NROW(data), x$n_observations),
      class = "latents_bad_inference_data", call = NULL))
  }
  invisible(NULL)
}

#' Check that a frame really is in the fit's own row order
#'
#' Row count alone does not establish alignment: a reversed, resorted or
#' otherwise permuted frame has exactly the right number of rows and pairs every
#' assignment with the wrong observation. The fit already holds, per row, the
#' group index, the indicators and the occasion, so each of those columns the
#' caller supplies can be compared against the fit rather than trusted.
#'
#' A frame with no shared column, or with only repeated identifiers that cannot
#' distinguish rows within a group, does not establish its order. That warns
#' rather than passing silently.
#'
#' @param x A fitted model of this package.
#' @param data The frame to check, already known to have the right row count.
#' @return The names of the columns that were checked, invisibly.
#' @noRd
.multilpa_check_alignment <- function(x, data) {
  checked <- character()
  disagreeing <- character()
  record <- function(name, agrees) {
    checked <<- c(checked, name)
    if (!isTRUE(agrees)) disagreeing <<- c(disagreeing, name)
  }
  if (!is.null(x$id) && x$id %in% names(data) &&
      !is.null(x$group_values) && !is.null(x$group_index)) {
    supplied_index <- match(data[[x$id]], x$group_values)
    record(x$id, identical(as.integer(supplied_index), as.integer(x$group_index)))
  }
  if (!is.null(x$time) && x$time %in% names(data) && !is.null(x$time_values)) {
    record(x$time, .multilpa_alignment_values(data[[x$time]], x$time_values))
  }
  continuous <- intersect(colnames(x$indicator_data), names(data))
  reconstructed <- .multilpa_uncentered_indicators(x)
  lapply(continuous, function(name) {
    record(name, .multilpa_indicator_reproduced(x, name, data[[name]], reconstructed))
  })
  categorical <- intersect(colnames(x$categorical_data), names(data))
  lapply(categorical, function(name) {
    levels_for <- x$categorical_levels[[name]]
    codes <- if (is.null(levels_for)) data[[name]] else
      match(as.character(data[[name]]), levels_for)
    record(name, .multilpa_same_values(codes, x$categorical_data[, name]))
  })
  covariates <- .latents_direct_covariate_frame(x$extra_data)
  lapply(intersect(names(covariates), names(data)), function(name)
    record(name, .multilpa_alignment_values(data[[name]], covariates[[name]])))
  # The covariates of class membership moved the posteriors as the
  # indicators did: a frame that changes or permutes them pairs each
  # posterior with another row's covariates.
  membership <- .multilpa_membership_covariate_frame(x)
  lapply(setdiff(intersect(names(membership), names(data)), names(covariates)), function(name)
    record(name, .multilpa_alignment_values(data[[name]], membership[[name]])))
  # Censored indicators are read from the prepared data, so every fit that
  # carries them is checked, whatever names it records them under.
  censored <- colnames(x$extra_data$censored)
  extra_names <- intersect(c(x$ordinal, x$count, censored), names(data))
  if (length(extra_names) > 0L) {
    original <- .latents_draw_extra_columns(x$extra_data)
    lapply(extra_names, function(name) {
      native <- x$extra_data$ordinal_values[[name]]
      # A row of weight zero may hold an ordinal value the fit never modelled,
      # stored as NA: compare the codes as the fit encoded them first.
      if (name %in% x$ordinal) {
        value <- data[[name]]
        codes <- if (is.numeric(value) && !is.null(native)) match(value, native) else
          match(as.character(value), x$extra_data$ordinal_levels[[name]])
        if (.multilpa_same_values(codes, x$extra_data$ordinal[, name])) {
          return(record(name, TRUE))
        }
      }
      stored <- original[[name]]
      if (is.numeric(data[[name]]) && !is.null(native)) {
        stored <- native[x$extra_data$ordinal[, name]]
      }
      record(name, .multilpa_alignment_values(data[[name]], stored))
    })
  }
  if (length(disagreeing) > 0L) {
    stop(errorCondition(sprintf(
      "`data` is not in the order the model was fitted in: %s disagree%s with the fit row by row.",
      paste(sprintf("`%s`", disagreeing), collapse = ", "),
      if (length(disagreeing) == 1L) "s" else ""),
      class = "latents_bad_inference_data", call = NULL))
  }
  # A fit that carries no row-level record of its own has nothing to compare
  # against. Otherwise the supplied columns establish order if their observed
  # combinations uniquely identify rows, or if they contain the complete
  # fitted input (indistinguishable duplicate input rows then share a fitted
  # posterior). A repeated group identifier alone cannot distinguish a swap
  # of two different observations within that group.
  # A single-level fit's identifier is generated internally, so no caller's
  # frame carries it; it is not a column the caller can be asked for.
  checkable <- c(if (!is.null(x$group_values) && !is.null(x$group_index) &&
                     !isTRUE(x$single_level)) x$id,
                 if (!is.null(x$time_values)) x$time,
                 colnames(x$indicator_data), colnames(x$categorical_data),
                 x$ordinal, x$count, censored)
  measurements <- c(colnames(x$indicator_data), colnames(x$categorical_data),
                    x$ordinal, x$count, censored)
  unique_rows <- length(checked) > 0L && !anyDuplicated(data[checked])
  complete_inputs <- length(measurements) > 0L &&
    all(checkable %in% checked)
  if (length(checkable) > 0L && !unique_rows && !complete_inputs) {
    warning(warningCondition(sprintf(
      "`data` does not establish its row order uniquely against the fit; include more fitted columns (for example %s) to have it verified.",
      paste(sprintf("`%s`", checkable), collapse = ", ")),
      class = "latents_unverified_alignment"))
  }
  invisible(checked)
}

#' The stages of a fit as a tidy table
#'
#' An ordinary fit has one stage, estimated jointly; a staged fit has two, the
#' second holding the first's measurement solution fixed. Both are described by
#' the same columns, so a caller need not branch on which kind of fit it holds.
#'
#' @param x A fitted `multilpa` model.
#' @return One row per estimation stage.
#' @noRd
.multilpa_stage_frame <- function(x) {
  describe <- function(stage, fit, held) {
    data.frame(stage = stage, group_classes = fit$n_group_classes,
               fixed = if (length(held) == 0L) NA_character_ else
                 paste(held, collapse = ", "),
               log_likelihood = fit$log_likelihood,
               parameters = fit$n_parameters,
               parameters_with_measurement =
                 fit$n_parameters_with_measurement %||% fit$n_parameters,
               converged = fit$converged, row.names = NULL)
  }
  if (is.null(x$stage_one)) {
    return(describe("joint", x, x$fixed %||% character()))
  }
  rbind(describe("measurement", x$stage_one, character()),
        describe("membership", x, x$fixed %||% character()))
}

#' Names of the Gaussian indicators in a fit
#'
#' Fits made before categorical indicators existed carry no `continuous` field,
#' so their indicators are all Gaussian.
#'
#' @param x A fitted `multilpa` model.
#' @return Character vector of continuous indicator names.
#' @noRd
.multilpa_continuous_names <- function(x) {
  x$continuous %||% x$vars
}

#' Measurement parameters as a tidy table
#' @param x A fitted `multilpa` model.
#' @return One row per profile and continuous indicator.
#' @noRd
.multilpa_profile_frame <- function(x, data = NULL,
                                    scale = c("raw", "standardized"),
                                    standard_errors = !is.null(data)) {
  scale <- .latents_match_arg(scale, c("raw", "standardized"), "scale")
  vars <- .multilpa_continuous_names(x)
  n_profiles <- x$n_profiles
  # `spread` of one and `centre` of zero leave the raw scale untouched, so the
  # two scales share one code path and cannot drift apart.
  basis <- if (identical(scale, "standardized") && length(vars) > 0L) {
    .multilpa_standardization(x, vars)
  } else {
    list(centre = rep(0, length(vars)),
         spread = rep(1, length(vars)))
  }
  means <- sweep(sweep(x$means, 2L, basis$centre, "-"), 2L, basis$spread, "/")
  variances <- sweep(x$variances, 2L, basis$spread^2, "/")
  frame <- data.frame(
    profile = rep(seq_len(n_profiles), each = length(vars)),
    indicator = rep(vars, times = n_profiles),
    mean = as.vector(t(means)),
    variance = as.vector(t(variances)),
    # Derived rather than read from the fit, because not every result class
    # stores a standard-deviation matrix.
    standard_deviation = sqrt(as.vector(t(variances))))
  if (!isTRUE(standard_errors)) return(frame)
  # An all-categorical fit has no Gaussian rows, but its table keeps the
  # columns every other fit's has, so a caller can bind or select them.
  if (nrow(frame) == 0L) {
    frame$mean_standard_error <- numeric()
    frame$variance_standard_error <- numeric()
    return(frame)
  }
  # A response probability on its bound is held there and everything else
  # is reported conditionally on it, as the response table does; refusing
  # the whole table left the means without errors whenever one class never
  # used one category (review 2026-10-26 round 2, INF2-3).
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  if (is.null(errors)) {
    frame$mean_standard_error <- NA_real_
    frame$variance_standard_error <- NA_real_
    return(frame)
  }
  row_spread <- rep(basis$spread, times = n_profiles)
  # Standardizing divides each estimate by a constant, so its standard error
  # divides by the same constant; a table must not mix the two scales.
  frame$mean_standard_error <- .multilpa_match_error(errors, "mean",
    frame$profile, frame$indicator) / row_spread
  frame$variance_standard_error <- .multilpa_variance_error(
    errors, frame$profile, frame$indicator) / row_spread^2
  frame
}

#' The observed centre and spread each indicator is standardized by
#'
#' The same grand mean and observed standard deviation that
#' `plot(scale = "standardized")` divides by, so the plotted shape and the
#' table of numbers behind it cannot disagree. The spread is the observed
#' standard deviation of the indicator, not the within-profile residual one,
#' so the standardized means are comparable across indicators without being
#' effect sizes.
#' Both weighted and unweighted fits use the population standard deviation.
#' Weighted fits use positive-weight moments, so absent units cannot shift the
#' scale, and unit weights and integer replication give the same reference.
#'
#' @param x A fitted model of this package.
#' @param vars The continuous indicator names of that fit.
#' @return A list of the numeric vectors `centre` and `spread`, one element per
#'   continuous indicator.
#' @noRd
.multilpa_standardization <- function(x, vars) {
  observed <- x$indicator_data
  if (is.null(observed) || ncol(observed) != length(vars)) {
    stop(errorCondition(
      "This fit did not retain indicator data, so it cannot be standardized.",
      class = "latents_no_indicator_data", call = NULL))
  }
  weights <- if (is.null(x$sampling_weights)) NULL else
    unname(x$sampling_weights)[x$group_index]
  centre <- if (is.null(weights)) unname(colMeans(observed, na.rm = TRUE)) else
    vapply(seq_along(vars), function(index) {
      kept <- !is.na(observed[, index]) & weights > 0
      stats::weighted.mean(observed[kept, index], weights[kept])
    }, numeric(1))
  spread <- vapply(seq_along(vars), function(index) {
    if (is.null(weights)) {
      return(sqrt(mean((observed[, index] - centre[index])^2, na.rm = TRUE)))
    }
    kept <- !is.na(observed[, index]) & weights > 0
    sqrt(stats::weighted.mean((observed[kept, index] - centre[index])^2, weights[kept]))
  }, numeric(1))
  if (any(!is.finite(spread)) || any(spread <= 0)) {
    stop(errorCondition(
      "An indicator has zero or undefined standard deviation.",
      class = "latents_bad_scale", call = NULL))
  }
  list(centre = centre, spread = spread)
}

#' Standard errors for the measurement parameters of a fit
#'
#' [parameter_inference()] reports one row per free parameter, which is the
#' right shape for reading coefficients and the wrong one for reading a
#' measurement model. This fetches them so the measurement tables can carry
#' their own errors in the shape they already have.
#'
#' @param x A fitted model of this package.
#' @param data The data frame the model was fitted to, or `NULL` for the
#'   columns the fit stores.
#' @param boundary Passed to [parameter_inference()].
#' @return The inference table, restricted to measurement parameters.
#' @noRd
.multilpa_measurement_errors <- function(x, data, boundary = "error") {
  inference <- .latents_inference(x, data, boundary = boundary)
  inference[inference$level == "measurement", , drop = FALSE]
}

#' Standard errors for a measurement table, or the reason there are none
#'
#' A measurement table carries its standard errors by default, computed from
#' the data the fit stores. When the caller passed `data`, a fit that cannot
#' supply them raises, as asked. By default the table is still returned, with
#' the error columns missing-valued, and a classed message gives the reason
#' (a bound-active or unconverged fit, singular information, or a family
#' without inference).
#' @param x A fitted model of this package.
#' @param data The caller's `data`, or `NULL`.
#' @param boundary Passed to [parameter_inference()].
#' @return The measurement rows of the inference table, or `NULL`.
#' @noRd
.multilpa_table_errors <- function(x, data, boundary = "error") {
  if (!is.null(data)) return(.multilpa_measurement_errors(x, data, boundary))
  refusals <- c("latents_boundary_fit", "latents_no_converge",
                "latents_singular_information", "latents_unsupported_inference",
                "latents_unsupported_noise", "latents_incomplete_fit",
                "latents_too_few_groups", "latents_bad_inference_data")
  tryCatch(.multilpa_measurement_errors(x, NULL, boundary),
           error = function(condition) {
             if (!inherits(condition, refusals)) stop(condition)
             .multilpa_notice(sprintf(
               "No standard errors in this table: %s", conditionMessage(condition)),
               class = "latents_no_standard_errors")
             NULL
           })
}

#' Look up one measurement standard error per requested cell
#'
#' The term is spelled here the way every inference table spells it: a single
#' label is its own text, and a pair (`category` given) is joined by
#' `.latents_term()`, the helper the producers use.
#' @param errors Measurement rows of an inference table.
#' @param parameter Which kind of parameter to take.
#' @param profile Profile indices (or `"shared"`) wanted, one per output row.
#' @param term Labels wanted, one per output row: the indicator.
#' @param category `NULL` for a single-label term, or the second label of a
#'   paired term (a category, or the indicator again for a variance on the
#'   diagonal of a covariance), one per output row.
#' @return A numeric vector, `NA_real_` where the fit reports no such parameter.
#' @noRd
.multilpa_match_error <- function(errors, parameter, profile, term, category = NULL) {
  stopifnot("`category` must be NULL or one label per `term`" =
              is.null(category) || length(category) == length(term))
  wanted <- errors[errors$parameter == parameter, , drop = FALSE]
  if (nrow(wanted) == 0L) return(rep(NA_real_, length(profile)))
  if (!is.null(category)) term <- .latents_term(term, category)
  key <- paste(sub("^profile_", "", wanted$outcome), wanted$term, sep = "\r")
  wanted$standard_error[match(paste(profile, term, sep = "\r"), key)]
}

#' The standard error of each profile's variance on each indicator
#'
#' A variance is reported under different labels depending on the structure:
#' as `variance` when the covariance is diagonal, as the diagonal `a:a` of the
#' covariance when it is full, and with outcome `shared` when it is equal
#' across profiles. All three are the variance the profile table reports. The
#' diagonal term is built, not found by splitting a term at `:`, so an
#' indicator whose name holds a colon is still found (review 2026-10-26, INF-4).
#' @param errors Measurement rows of an inference table.
#' @param profile,indicator One value per output row.
#' @return A numeric vector, `NA_real_` where no error is reported.
#' @noRd
.multilpa_variance_error <- function(errors, profile, indicator) {
  owned_by <- function(owner) {
    variance <- .multilpa_match_error(errors, "variance", owner, indicator)
    diagonal <- .multilpa_match_error(errors, "covariance", owner, indicator,
                                      category = indicator)
    ifelse(is.na(variance), diagonal, variance)
  }
  specific <- owned_by(profile)
  ifelse(is.na(specific), owned_by(rep("shared", length(profile))), specific)
}

#' Categorical response probabilities as a tidy table
#' @param x A fitted `multilpa` model.
#' @return One row per profile, categorical indicator and category.
#' @noRd
.multilpa_response_frame <- function(x, data = NULL,
                                     standard_errors = !is.null(data)) {
  stopifnot("`x` must be a fitted model of this package, or its summary" =
              .multilpa_any_fit(x) || inherits(x, "summary_multilpa"))
  blocks <- x$response_probabilities
  if (is.null(blocks) || length(blocks) == 0L) {
    empty <- data.frame(profile = integer(), indicator = character(),
                        category = character(), probability = numeric(),
                        threshold = numeric())
    # The same columns a categorical fit's table has, standard error included.
    if (isTRUE(standard_errors)) empty$probability_standard_error <- numeric()
    return(empty)
  }
  direct <- names(blocks)[.latents_categorical_direct_columns(x$extra_data)]
  rows <- lapply(names(blocks), function(indicator) {
    block <- blocks[[indicator]]
    # An indicator with direct effects is reported at a covariate of zero,
    # which can lie far from the data; its thresholds are formed on the log
    # scale, where an extreme one keeps its digits.
    thresholds <- if (indicator %in% direct) {
      .latents_categorical_direct_thresholds(block)
    } else .multilpa_categorical_thresholds(block)
    # The final category has cumulative probability one, so its threshold is
    # infinite and is reported as missing rather than as a number.
    thresholds <- cbind(thresholds, NA_real_)
    data.frame(
      profile = rep(seq_len(nrow(block)), times = ncol(block)),
      indicator = indicator,
      category = rep(colnames(block), each = nrow(block)),
      probability = as.vector(block),
      threshold = as.vector(thresholds))
  })
  frame <- do.call(rbind, rows)
  if (!isTRUE(standard_errors)) return(frame)
  # A probability on its bound has no standard error; it is held there and
  # reported as missing, and every other probability keeps its error.
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  if (is.null(errors)) {
    frame$probability_standard_error <- NA_real_
    return(frame)
  }
  frame$probability_standard_error <- .multilpa_match_error(errors, "response",
    frame$profile, frame$indicator, category = frame$category)
  frame
}

#' Profile prevalence within group classes as a tidy table
#' @param x A fitted `multilpa` model.
#' @return One row per group class and profile.
#' @noRd
.multilpa_probability_frame <- function(x) {
  stopifnot("`x` must be an `multilpa` fit, or its summary" =
              inherits(x, "multilpa") || inherits(x, "summary_multilpa"))
  n_types <- x$n_group_classes
  n_profiles <- x$n_profiles
  frame <- data.frame(
    group_class = rep(seq_len(n_types), each = n_profiles),
    profile = rep(seq_len(n_profiles), times = n_types),
    probability = as.vector(t(x$profile_probabilities)),
    group_class_probability = rep(unname(x$group_probabilities), each = n_profiles))
  if (!isTRUE(x$noise)) return(frame)
  # The noise component's share, as profile 0 (one group class only).
  rbind(frame, data.frame(group_class = 1L, profile = 0L,
                          probability = x$noise_probability,
                          group_class_probability = unname(x$group_probabilities[1L])))
}

#' Individual posteriors as a tidy table
#' @param x A fitted `multilpa` model.
#' @return One row per input individual, in the original row order.
#' @noRd
.multilpa_posterior_frame <- function(x, format = "long") {
  stopifnot("`format` must be \"long\" or \"wide\"" =
              format %in% c("long", "wide"))
  # A noise component is class 0, the last posterior column.
  class_posteriors <- .multilpa_reported_posteriors(x)
  classes <- c(seq_len(x$n_profiles), if (isTRUE(x$noise)) 0L)
  modal <- classes[max.col(class_posteriors, ties.method = "first")]
  if (identical(format, "wide")) {
    posteriors <- as.data.frame(unname(class_posteriors))
    names(posteriors) <- c(sprintf("posterior_profile_%d", seq_len(x$n_profiles)),
                           if (isTRUE(x$noise)) "posterior_noise")
    return(cbind(data.frame(row = seq_len(x$n_observations),
                            group = x$group_values[x$group_index],
                            profile = modal),
                 posteriors))
  }
  # One row per individual and profile. The wide form's column set grows with the
  # number of profiles, so no caller can address it generically; it stays
  # available because joining posteriors back onto the fitting data wants one row
  # per individual, but it is no longer what the accessor hands back by default.
  data.frame(
    row = rep(seq_len(x$n_observations), times = length(classes)),
    group = rep(x$group_values[x$group_index], times = length(classes)),
    profile = rep(classes, each = x$n_observations),
    posterior = as.vector(class_posteriors),
    modal = rep(classes, each = x$n_observations) ==
      rep(modal, times = length(classes)))
}

#' Group posteriors as a tidy table
#' @param x A fitted `multilpa` model.
#' @return One row per observed group, in first-occurrence order.
#' @noRd
.multilpa_group_posterior_frame <- function(x, format = "long") {
  stopifnot("`format` must be \"long\" or \"wide\"" =
              format %in% c("long", "wide"))
  group_posteriors <- .multilpa_reported_posteriors(x, "groups")
  modal <- max.col(group_posteriors, ties.method = "first")
  sizes <- tabulate(x$group_index, nbins = length(x$group_values))
  if (identical(format, "long")) {
    n_groups <- length(x$group_values)
    return(data.frame(
      group = rep(x$group_values, times = x$n_group_classes),
      group_size = rep(sizes, times = x$n_group_classes),
      log_likelihood = rep(unname(x$group_log_likelihood),
                           times = x$n_group_classes),
      group_class = rep(seq_len(x$n_group_classes), each = n_groups),
      posterior = as.vector(group_posteriors),
      modal = rep(seq_len(x$n_group_classes), each = n_groups) ==
        rep(modal, times = x$n_group_classes)))
  }
  posteriors <- as.data.frame(unname(group_posteriors))
  names(posteriors) <- sprintf("posterior_group_class_%d", seq_len(x$n_group_classes))
  # Sizes and modal classes are derived rather than read from the fit, because
  # not every result class stores them as fields.
  cbind(data.frame(group = x$group_values,
                   group_size = sizes,
                   group_class = modal,
                   log_likelihood = unname(x$group_log_likelihood)),
        posteriors)
}

#' @noRd
#' @export
as.data.frame.multilpa_enumeration <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be an object of class `multilpa_enumeration`" = inherits(x, "multilpa_enumeration"))
  .multilpa_coerce(x, row.names, list(...))
}


#' Identify mixing-probability coefficient names
#' @param parameter Character vector of natural-scale parameter names.
#' @return Logical vector marking probability parameters.
#' @noRd
.multilpa_is_probability <- function(parameter) {
  stopifnot("`parameter` must be character" = is.character(parameter))
  grepl("^(profile|group)_probability\\[", parameter)
}

#' @noRd
#' @export
print.multilpa_enumeration <- function(x, ...) {
  stopifnot("`x` must be an `multilpa_enumeration` result" =
              inherits(x, "multilpa_enumeration"))
  table <- .multilpa_enumeration_grid(x)
  cat(sprintf("Class enumeration: %d candidate models%s\n", nrow(table),
              .latents_enumeration_type_label(x)))
  # Printed rounded; every column at full precision is in as.data.frame(x).
  columns <- intersect(c("candidate", "n_profiles", "n_group_classes", "model",
                         "log_likelihood", "n_parameters", "aic", "bic_groups",
                         "bic_individual", "icl_individual", "profile_entropy",
                         "group_entropy", "avepp_min", "avepp_max",
                         "avepp_mean", "avepp_below",
                         "group_avepp_min", "group_avepp_max",
                         "group_avepp_mean", "group_avepp_below",
                         "converged", "boundary",
                         "n_best_replicated"),
                       names(table))
  # A column with no value in any row (the covariance structure of an LCA
  # grid) carries nothing to read, and a single-level grid's two BICs agree.
  columns <- columns[vapply(columns, function(column) !all(is.na(table[[column]])),
                            logical(1))]
  if (all(c("bic_groups", "bic_individual") %in% columns) &&
      isTRUE(all.equal(table$bic_groups, table$bic_individual))) {
    columns <- setdiff(columns, "bic_individual")
  }
  if ("n_group_classes" %in% columns && all(table$n_group_classes %in% 1L)) {
    columns <- setdiff(columns, "n_group_classes")
  }
  shown <- table[, columns, drop = FALSE]
  two <- intersect(c("log_likelihood", "aic", "bic_groups", "bic_individual",
                     "icl_individual"), columns)
  three <- intersect(c("profile_entropy", "group_entropy", "avepp_min", "avepp_max",
                       "avepp_mean", "group_avepp_min", "group_avepp_max",
                       "group_avepp_mean"), columns)
  shown[two] <- lapply(shown[two], round, digits = 2L)
  shown[three] <- lapply(shown[three], round, digits = 3L)
  print(shown, row.names = FALSE, ...)
  cat("Every column, unrounded: as.data.frame(x).\n")
  # A candidate that produced no fit is reported apart from one that was
  # fitted but stopped short of convergence: the remedies differ.
  failed <- is.na(table$log_likelihood)
  unconverged <- !failed & !(table$converged %in% TRUE)
  if (any(failed)) {
    cat(sprintf(paste("%d candidate(s) failed to fit; the `error` column of",
                      "as.data.frame(x) gives the reason.\n"), sum(failed)))
  }
  if (any(unconverged)) {
    cat(sprintf("%d candidate(s) were fitted but did not converge; see as.data.frame(x).\n",
                sum(unconverged)))
  }
  cat("No candidate is selected automatically. Compare one convention consistently.\n")
  invisible(x)
}


#' Get the estimates of a fitted profile or class model as starting values for
#' another fit
#'
#' `starting_values()` returns the parameter estimates of a fitted profile or
#' class model in the form [multilpa()] accepts as `start`, so that a second fit
#' begins from the first one's solution. The measurement parameters can be taken
#' alone, for a refit that estimates the class probabilities anew. Starting
#' values are where the estimation begins, not constraints: to hold parameters
#' fixed, use the `fixed` argument of the fitting function.
#'
#' This is a utility for controlled refitting. `starting_values()` checks
#' that the blocks it needs are present; the fitting function checks their
#' dimensions and values.
#'
#' @param x The source of the values, one of:
#'   * a fit from [lpa()], [lca()], [multilpa()] or [multilca()] without
#'     membership covariates;
#'   * a list with `profile_probabilities`, `group_probabilities` and the
#'     measurement blocks the model uses: `means` with `variances` or
#'     `covariances` for continuous indicators, `response_probabilities`
#'     for categorical ones (a model with only categorical indicators
#'     needs no `means`). Other elements are ignored.
#'
#'   A fit with membership covariates and a model of another family carry
#'   no such blocks and raise `latents_bad_start`, as does a transition fit
#'   from [lta()], which takes no `start`.
#' @param what Which blocks to return:
#'   * `"all"` (default): the measurement blocks and the mixing blocks
#'     (`profile_probabilities` and `group_probabilities`);
#'   * `"measurement"`: the measurement blocks only. The mixing blocks are
#'     sized for the model that produced them, so leave them out for a
#'     refit with another number of group classes, together with `fixed`
#'     in [multilpa()].
#' @param covariance How the within-profile covariances are returned:
#'   * `"auto"` (default): `covariances` when `x` has them (a fit with a
#'     full covariance structure), otherwise `variances`;
#'   * `"drop"`: always `variances`, the diagonal form;
#'   * `"keep"`: `covariances`, raising `latents_bad_start` when `x` has
#'     none.
#' @return An object of class `multilpa_start`: the list that [multilpa()]
#'   accepts as `start`, which can be passed on as it is. Its elements:
#'   * `means`: a matrix, profiles by continuous indicators;
#'   * `variances`: a matrix of the same shape; or, when covariances are
#'     returned, `covariances` in its place: an array, indicators by
#'     indicators by profiles;
#'   * `profile_probabilities`: a matrix, group classes by profiles, and
#'     `group_probabilities`: a vector with one value per group class.
#'     Both are left out under `what = "measurement"`;
#'   * `response_probabilities`: for a model with categorical indicators,
#'     a list with one matrix per indicator, profiles by categories.
#'
#'   The Gaussian blocks are unnamed and matched by position.
#'   `response_probabilities` keeps the indicator and category names, and
#'   [multilpa()] matches its blocks by them.
#'
#'   Printing the object summarises the blocks. `as.data.frame()` returns
#'   the means and variances as a table, one row per profile and
#'   indicator, and [get_results()] the tables `"profiles"`, `"responses"`,
#'   `"profile_probabilities"` and `"covariances"`.
#'
#'   Conditions raised:
#'   * `latents_bad_start`: `x` lacks a block that is needed, is a
#'     transition fit, or has no covariances under `covariance = "keep"`.
#'     [multilpa()] raises the same class for a `start` whose categorical
#'     indicators or categories do not match the model;
#'   * `latents_unsupported_noise`: `x` is a fit with a noise component;
#'   * `latents_bad_argument`: `x` is not a list.
#' @seealso [get_results()] for the values as tidy tables; [fit_staged()] for
#'   two-stage estimation with fixed measurement parameters.
#' @examples
#' set.seed(7)
#' example_data <- data.frame(
#'   school = rep(seq_len(12), each = 10),
#'   score_a = rnorm(120), score_b = rnorm(120)
#' )
#' fit <- multilpa(example_data, c("score_a", "score_b"), "school",
#'                 n_profiles = 2, n_group_classes = 1, n_starts = 2, seed = 1)
#' starting_values(fit)
#' as.data.frame(starting_values(fit))
#' refit <- multilpa(example_data, c("score_a", "score_b"), "school",
#'                   n_profiles = 2, n_group_classes = 1, n_starts = 1,
#'                   start = starting_values(fit))
#' logLik(refit)
#' @export
starting_values <- function(x, covariance = c("auto", "drop", "keep"),
                            what = c("all", "measurement")) {
  if (!is.list(x)) {
    stop(errorCondition(sprintf(
      "`x` must be a fitted `multilpa` model or a list of starting values, but it is %s.",
      .latents_describe(x)), class = "latents_bad_argument", call = NULL))
  }
  .multilpa_refuse_noise(x, "starting_values()")
  if (inherits(x, c("multilpa_transitions", "multilpa_lta"))) {
    stop(errorCondition(paste(
      "`starting_values()` does not read a transition fit: `lta()` takes no",
      "`start`, and its measurement is held per occasion block. Use",
      "`get_results()` for its estimates."),
      class = "latents_bad_start", call = NULL))
  }
  covariance <- .latents_match_arg(covariance, c("auto", "drop", "keep"),
                                  "covariance")
  what <- .latents_match_arg(what, c("all", "measurement"), "what")
  has_responses <- !is.null(x$response_probabilities)
  # A model with only categorical indicators carries no Gaussian block.
  required <- c("means", "profile_probabilities", "group_probabilities")
  if (has_responses && is.null(x$means)) {
    required <- setdiff(required, "means")
  }
  missing_fields <- setdiff(required, names(x))
  if (length(missing_fields) > 0L) {
    stop(errorCondition(sprintf("`x` is missing starting values for %s.",
                                paste(missing_fields, collapse = ", ")),
                        class = "latents_bad_start", call = NULL))
  }
  has_covariances <- !is.null(x$covariances)
  if (identical(covariance, "keep") && !has_covariances) {
    stop(errorCondition("`x` carries no covariances to keep.",
                        class = "latents_bad_start", call = NULL))
  }
  use_covariances <- has_covariances && !identical(covariance, "drop")
  n_profiles <- ncol(as.matrix(x$profile_probabilities))
  means <- x$means %||% matrix(0, n_profiles, 0L)
  variances <- x$variances
  if (is.null(variances)) {
    if (has_responses && ncol(as.matrix(means)) == 0L) {
      variances <- matrix(0, n_profiles, 0L)
    } else if (!has_covariances) {
      stop(errorCondition("`x` is missing starting values for variances.",
                          class = "latents_bad_start", call = NULL))
    } else {
    dimension <- dim(x$covariances)[1L]
    variances <- t(matrix(vapply(seq_len(dim(x$covariances)[3L]), function(profile) {
      diag(matrix(x$covariances[, , profile], dimension, dimension))
    }, numeric(dimension)), nrow = dimension, ncol = n_profiles))
    }
  }
  start <- list(means = unname(as.matrix(means)),
                variances = unname(as.matrix(variances)),
                profile_probabilities = unname(as.matrix(x$profile_probabilities)),
                group_probabilities = unname(as.vector(x$group_probabilities)))
  if (use_covariances) {
    start$covariances <- unname(x$covariances)
    start$variances <- NULL
  }
  if (has_responses) {
    # The item and category labels are the only thing that tells a later fit
    # which block belongs to which indicator. Stripping them left the blocks to
    # be matched by position, so a fit that names its categorical indicators in
    # another order attached a whole item's distribution to the wrong item and
    # reported the result as an ordinary likelihood. `multilpa(start = )` aligns
    # on these labels and refuses ones it cannot place; the profile row names
    # carry no such meaning and are still dropped.
    start$response_probabilities <- lapply(x$response_probabilities,
                                           function(block) {
      block <- as.matrix(block)
      dimnames(block) <- list(NULL, colnames(block))
      block
    })
  }
  # The mixing blocks are sized for the model that produced them, so a staged
  # fit that changes the number of group classes must not carry them across.
  if (identical(what, "measurement")) {
    start[c("profile_probabilities", "group_probabilities")] <- NULL
  }
  # Classed so that the blocks can be printed and tabulated; the payload is
  # the plain list `multilpa(start = )` validates, and a class attribute does
  # not change how that validation reads it.
  class(start) <- "multilpa_start"
  start
}

#' @noRd
#' @export
print.multilpa_start <- function(x, ...) {
  stopifnot("`x` must be a `multilpa_start` object" =
              inherits(x, "multilpa_start"))
  n_profiles <- nrow(as.matrix(x$means))
  n_indicators <- ncol(as.matrix(x$means))
  cat(sprintf("Starting values: %d profile(s), %d continuous indicator(s)\n",
              n_profiles, n_indicators))
  cat(sprintf("Residual covariance: %s\n",
              if (is.null(x$covariances)) "diagonal" else "full"))
  cat(sprintf("Categorical indicators: %d\n",
              length(x$response_probabilities)))
  cat(sprintf("Mixing blocks: %s\n",
              if (is.null(x$profile_probabilities)) "none (measurement only)"
              else sprintf("%d group class(es)",
                           length(x$group_probabilities))))
  cat("Pass this to multilpa(start = ) as it is.\n")
  invisible(x)
}

#' @noRd
#' @export
summary.multilpa_start <- function(object, ...) {
  stopifnot("`object` must be a `multilpa_start` object" =
              inherits(object, "multilpa_start"))
  .multilpa_reject_extra_arguments(list(...), "summary()", .multilpa_summary_advice())
  # A starting-value set is already the collection of its tables, which
  # get_results() reads; summary.default listed its internal blocks as a
  # Length/Class/Mode table instead (review 2026-10-27).
  object
}

#' @noRd
#' @export
as.data.frame.multilpa_start <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be an object of class `multilpa_start`" = inherits(x, "multilpa_start"))
  .multilpa_coerce(x, row.names, list(...))
}

#' The Gaussian block of a starting-value set as a tidy table
#' @param x A `multilpa_start` object.
#' @return One row per profile and continuous indicator.
#' @noRd
.multilpa_start_profile_frame <- function(x) {
  means <- as.matrix(x$means)
  variances <- .multilpa_start_variances(x)
  if (ncol(means) == 0L) {
    return(data.frame(profile = integer(), indicator = integer(),
                      mean = numeric(), variance = numeric(),
                      standard_deviation = numeric()))
  }
  data.frame(profile = rep(seq_len(nrow(means)), each = ncol(means)),
             indicator = rep(seq_len(ncol(means)), times = nrow(means)),
             mean = as.vector(t(means)),
             variance = as.vector(t(variances)),
             standard_deviation = sqrt(as.vector(t(variances))))
}

#' The variances a starting-value set implies
#'
#' The full-covariance parameterization carries no `variances` block, but its
#' covariance array states them on its diagonal.
#'
#' @param x A `multilpa_start` object.
#' @return A profiles by indicators matrix.
#' @noRd
.multilpa_start_variances <- function(x) {
  if (!is.null(x$variances)) return(as.matrix(x$variances))
  n_indicators <- dim(x$covariances)[1L]
  values <- vapply(seq_len(dim(x$covariances)[3L]), function(profile) {
    diag(matrix(x$covariances[, , profile], n_indicators, n_indicators))
  }, numeric(n_indicators))
  matrix(values, nrow = dim(x$covariances)[3L], ncol = n_indicators,
         byrow = TRUE)
}

#' The categorical block of a starting-value set as a tidy table
#' @param x A `multilpa_start` object.
#' @return One row per profile, categorical indicator and category.
#' @noRd
.multilpa_start_response_frame <- function(x) {
  blocks <- x$response_probabilities
  if (length(blocks) == 0L) {
    return(data.frame(profile = integer(), indicator = integer(),
                      category = integer(), probability = numeric()))
  }
  ## A start now carries the indicator and category labels when it came from
  ## `starting_values()`, and those are what a reader wants to see -- the fitted
  ## object's own response table reports them. An unlabelled start, which is
  ## still a supported input, has only positions to report, so fall back to them
  ## rather than inventing names.
  block_names <- names(blocks)
  rows <- lapply(seq_along(blocks), function(indicator) {
    block <- as.matrix(blocks[[indicator]])
    categories <- colnames(block)
    data.frame(profile = rep(seq_len(nrow(block)), times = ncol(block)),
               indicator = if (is.null(block_names)) indicator else
                 block_names[indicator],
               category = if (is.null(categories))
                 rep(seq_len(ncol(block)), each = nrow(block)) else
                 rep(categories, each = nrow(block)),
               probability = as.vector(block),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' The mixing block of a starting-value set as a tidy table
#' @param x A `multilpa_start` object.
#' @return One row per group class and profile.
#' @noRd
.multilpa_start_probability_frame <- function(x) {
  # `what = "measurement"` deliberately drops the mixing blocks, so an empty
  # table is the honest answer rather than an error.
  if (is.null(x$profile_probabilities)) {
    return(data.frame(group_class = integer(), profile = integer(),
                      probability = numeric(),
                      group_class_probability = numeric()))
  }
  probabilities <- as.matrix(x$profile_probabilities)
  data.frame(group_class = rep(seq_len(nrow(probabilities)),
                               each = ncol(probabilities)),
             profile = rep(seq_len(ncol(probabilities)),
                           times = nrow(probabilities)),
             probability = as.vector(t(probabilities)),
             group_class_probability = rep(unname(x$group_probabilities),
                                           each = ncol(probabilities)))
}

#' The residual covariances a starting-value set implies
#' @param x A `multilpa_start` object.
#' @return One row per profile and ordered pair of continuous indicators.
#' @noRd
.multilpa_start_covariance_frame <- function(x) {
  variances <- .multilpa_start_variances(x)
  n_indicators <- ncol(variances)
  if (n_indicators == 0L) {
    return(data.frame(profile = integer(), indicator = integer(),
                      indicator_2 = integer(), covariance = numeric()))
  }
  blocks <- lapply(seq_len(nrow(variances)), function(profile) {
    block <- if (is.null(x$covariances)) {
      diag(variances[profile, ], n_indicators, n_indicators)
    } else {
      matrix(x$covariances[, , profile], n_indicators, n_indicators)
    }
    data.frame(profile = profile,
               indicator = rep(seq_len(n_indicators), times = n_indicators),
               indicator_2 = rep(seq_len(n_indicators), each = n_indicators),
               covariance = as.vector(block))
  })
  do.call(rbind, blocks)
}

#' @noRd
#' @export
as.data.frame.multilpa_covariates <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be an object of class `multilpa_covariates`" =
              inherits(x, "multilpa_covariates"))
  .multilpa_coerce(x, row.names, list(...))
}

#' Membership regression coefficients as a tidy table
#' @return One row per estimated coefficient at either level.
#' @noRd
.multilpa_coefficient_frame <- function(x) {
  blocks <- list(profile = x$profile_coefficients, group = x$group_coefficients)
  rows <- lapply(names(blocks), function(level) {
    block <- blocks[[level]]
    if (is.null(block) || length(block) == 0L) return(NULL)
    data.frame(level = level,
               outcome = rep(colnames(block), each = nrow(block)),
               term = rep(rownames(block), times = ncol(block)),
               # These are multinomial logits, not probabilities. Naming the
               # parameter is what stops the table being read as the latter, and
               # it matches the decomposition parameter_inference() reports.
               parameter = "logit",
               estimate = as.vector(block))
  })
  result <- do.call(rbind, rows)
  if (is.null(result)) {
    return(data.frame(level = character(), outcome = character(),
                      term = character(), parameter = character(),
                      estimate = numeric()))
  }
  result
}
