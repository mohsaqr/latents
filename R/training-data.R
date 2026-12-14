# Training data: partially known class membership in mixture_regression().
#
# Mplus's VARIABLE: TRAINING (User's Guide chapter 15; example 7.24, the
# complier average causal effect). Every unit i carries a non-negative weight
# w_ik for every class k, and the likelihood is
#
#   L = prod_i sum_k w_ik pi_k(x_i) f_k(y_i | x_i).
#
# 0/1 weights say which classes a unit may belong to (Mplus type MEMBERSHIP):
# one 1 is a known class, several an allowed set, all ones an unrestricted
# unit. Other weights are prior weights of the unit's classes (Mplus type
# PRIORS). The weights multiply the class densities, so the E-step is
# tau_ik = w_ik pi_k f_ik / sum_j w_ij pi_j f_ij and the M-step is the
# ordinary one: the estimator is the regression engine's own, fed
# log f_ik + log w_ik (`.mixture_training_density()`), and so are its scores
# and information. Unlike `known_class`, which crosses a second, observed
# class variable with the latent classes, training data restricts the latent
# classes themselves, and the classes keep the numbers the caller gave them.

#' Refuse `training` with a model it is not fitted for
#' @param training The caller's `training`.
#' @param combined A named logical vector: what else the caller asked for.
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.mixture_training_scope <- function(training, combined) {
  if (is.null(training) || !any(combined)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`training` is not combined with %s. Training data restricts the classes",
    "of the rows of a single-outcome mixture regression."),
    paste(names(combined)[combined], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Read `training` as a row-by-class matrix of weights
#'
#' @param training One column name of `data` (class numbers, `NA` unknown),
#'   `n_classes` column names of `data`, or a matrix or data frame with one
#'   row per row of `data` and one column per class.
#' @param data The caller's data frame.
#' @param n_classes The number of classes.
#' @return A `nrow(data)` by `n_classes` matrix of non-negative weights; a
#'   row of ones is an unrestricted unit. Raises `latents_bad_argument` for a
#'   malformed `training` and `latents_bad_data` for values it cannot hold.
#' @noRd
.mixture_training_weights <- function(training, data, n_classes) {
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  n <- nrow(data)
  if (is.character(training)) {
    .latents_require(
      "`training` must name one column of class numbers, or one column per class" =
        !anyNA(training) && length(training) %in% unique(c(1L, n_classes)) &&
        !anyDuplicated(training))
    absent <- setdiff(training, names(data))
    if (length(absent) > 0L) {
      bad_data(sprintf("`training` names %s, which `data` does not have.",
                       paste(sprintf("`%s`", absent), collapse = ", ")))
    }
    if (length(training) == 1L) {
      class <- data[[training]]
      if (is.factor(class) || !is.numeric(class) ||
          any(!is.na(class) & (class != floor(class) | class < 1 | class > n_classes))) {
        bad_data(sprintf(paste(
          "`training` column `%s` must hold class numbers between 1 and %d, `NA`",
          "for a unit whose class is unknown."), training, n_classes))
      }
      weights <- matrix(1, n, n_classes)
      known <- which(!is.na(class))
      weights[known, ] <- 0
      weights[cbind(known, as.integer(class[known]))] <- 1
      return(.mixture_training_checked(weights, n_classes))
    }
    training <- data[training]
  }
  .latents_require(
    "`training` must be column names of `data`, or a matrix or data frame with one row per row of `data` and one column per class" =
      (is.matrix(training) || is.data.frame(training)) &&
      nrow(training) == n && ncol(training) == n_classes)
  weights <- as.matrix(training)
  if (!is.numeric(weights)) bad_data("`training` must be numeric.")
  dimnames(weights) <- NULL
  # A row of missing values is a unit about which nothing is known.
  unknown <- rowSums(is.na(weights)) == n_classes
  weights[unknown, ] <- 1
  if (anyNA(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    bad_data(paste(
      "`training` must hold finite non-negative weights; a unit about which",
      "nothing is known has a row of ones (or a row of `NA`)."))
  }
  .mixture_training_checked(weights, n_classes)
}

#' Refuse training weights that exclude a unit or a class
#' @param weights The row-by-class weights.
#' @param n_classes The number of classes.
#' @return `weights`, or `latents_bad_data`.
#' @noRd
.mixture_training_checked <- function(weights, n_classes) {
  excluded <- which(rowSums(weights) <= 0)
  empty <- which(colSums(weights) <= 0)
  if (length(excluded) > 0L || length(empty) > 0L) {
    stop(errorCondition(paste(c(
      if (length(excluded) > 0L) sprintf(paste(
        "`training` allows %d units (the first is row %d) in no class; every",
        "unit needs a positive weight for at least one."), length(excluded),
        excluded[[1L]]),
      if (length(empty) > 0L) sprintf(
        "`training` allows no unit in class %s; fit fewer classes.",
        paste(empty, collapse = ", "))), collapse = " "),
      class = "latents_bad_data", call = NULL))
  }
  weights
}

#' Attach training data to a regression specification
#' @param spec The specification (rows are the classified units).
#' @param weights The row-by-class weights of the caller's data.
#' @return `spec` with `training` (the weights of the fitted rows) and
#'   `training_log_prior` (their logs, `-Inf` for an excluded class).
#' @noRd
.mixture_training_attach <- function(spec, weights) {
  kept <- weights[spec$kept_rows, , drop = FALSE]
  stopifnot("one training row per fitted row" = nrow(kept) == spec$n)
  spec$training <- .mixture_training_checked(kept, spec$n_classes)
  spec$training_log_prior <- log(spec$training)
  spec
}

#' The class log densities with the training weights
#' @param spec The specification.
#' @param log_density Rows by classes.
#' @return `log_density`, plus the log training weights when the model has
#'   training data.
#' @noRd
.mixture_training_density <- function(spec, log_density) {
  if (is.null(spec$training_log_prior)) return(log_density)
  stopifnot("training weights match the densities" =
              identical(dim(spec$training_log_prior), dim(log_density)))
  log_density + spec$training_log_prior
}

#' The training data of a fit, one row per fitted row
#' @param x A fitted mixture regression with training data.
#' @return A data frame: `row` (the row of the data), `status` (`"known"`,
#'   one class allowed; `"restricted"`, some classes excluded; `"weighted"`,
#'   prior weights; `"unknown"`), and one `weight_class_k` column per class.
#' @noRd
.mixture_training_table <- function(x) {
  weights <- x$spec$training
  allowed <- rowSums(weights > 0)
  binary <- rowSums(weights == 0 | weights == 1) == ncol(weights)
  flat <- rowSums(abs(weights - weights[, 1L]) > 0) == 0L
  status <- ifelse(allowed == 1L, "known", ifelse(flat, "unknown", ifelse(
    binary, "restricted", "weighted")))
  table <- data.frame(row = x$spec$kept_rows, status = status)
  table[paste0("weight_class_", seq_len(ncol(weights)))] <- as.data.frame(weights)
  table
}

#' One line on a fit's training data, for its print method
#' @param x A fitted mixture regression.
#' @return `NULL`, invisibly; prints a line when the fit has training data.
#' @noRd
.mixture_training_print <- function(x) {
  if (is.null(x$spec$training)) return(invisible(NULL))
  counts <- table(factor(.mixture_training_table(x)$status,
                         c("known", "restricted", "weighted", "unknown")))
  cat(sprintf("Training data: %d known, %d restricted, %d weighted, %d unknown\n",
              counts[["known"]], counts[["restricted"]], counts[["weighted"]],
              counts[["unknown"]]))
  invisible(NULL)
}
