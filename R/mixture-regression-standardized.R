# Standardized estimates of a mixture of Gaussian regressions.
#
# Within class k the response has the model variance
# Var(y | k) = b_k' S b_k + sigma_k^2, with b_k the slopes of the class (its
# own and the common ones) and S the sample covariance (divisor n) of the
# design columns they multiply. As in Mplus (OUTPUT: STANDARDIZED;
# Muthen & Muthen, 2017, ch. 18):
#   StdYX: slope b sd(x) / sd(y | k); intercept a / sd(y | k); residual
#          variance sigma^2 / Var(y | k)
#   StdY:  slope b / sd(y | k); intercept and residual variance as StdYX
#   Std:   the estimate itself (the model has no latent variable to
#          standardize by)
# The errors are the delta method over the fit's coefficients and the
# covariances in S, whose sampling covariance is the normal-theory one,
# cov(s_ij, s_kl) = (s_ik s_jl + s_il s_jk) / n, independent of the
# coefficients (the convention of the factor mixtures' table,
# R/factor-mixture-structural-methods.R).

#' Whether a mixture regression has a standardized table
#' @param x A fit of [mixture_regression()].
#' @return A single logical: a Gaussian response, one residual variance per
#'   class or one for all, and no random effects.
#' @noRd
.mixture_has_standardized <- function(x) {
  spec <- x$spec
  identical(spec$family, "gaussian") && isTRUE(spec$variance %in% c("varying", "equal")) &&
    is.null(spec$random_design)
}

#' The lower triangle of a symmetric matrix, and back
#' @param matrix A symmetric matrix; `values` its lower triangle by column.
#' @param p The matrix's order.
#' @return A vector, or the p by p matrix.
#' @noRd
.mixture_vech <- function(matrix) matrix[lower.tri(matrix, diag = TRUE)]
#' @rdname dot-mixture_vech
#' @noRd
.mixture_unvech <- function(values, p) {
  out <- matrix(0, p, p)
  out[lower.tri(out, diag = TRUE)] <- values
  out + t(out) - diag(diag(out), p)
}

#' The rows of the standardized table and where their values come from
#' @param spec The model specification.
#' @param names The names of the fit's coefficients.
#' @return A list: `rows` (class, parameter, term), per class the positions
#'   in the coefficient vector of the intercept, the slopes and the log
#'   residual standard deviation, and `columns`, the design columns the
#'   slopes multiply.
#' @noRd
.mixture_standardized_layout <- function(spec, names) {
  own <- setdiff(colnames(spec$x), "(Intercept)")
  common <- setdiff(colnames(spec$z), "(Intercept)")
  classes <- paste0("class_", seq_len(spec$n_classes))
  position <- function(name) {
    at <- match(name, names)
    stopifnot("every coefficient of the standardized table must be in the fit" = !anyNA(at))
    at
  }
  per_class <- lapply(classes, function(class) {
    intercept <- if ("(Intercept)" %in% colnames(spec$x)) {
      position(sprintf("coefficient.%s.(Intercept)", class))
    } else if ("(Intercept)" %in% colnames(spec$z)) {
      position("coefficient.common.(Intercept)")
    } else integer()
    list(intercept = intercept,
         slopes = c(if (length(own) > 0L) position(sprintf("coefficient.%s.%s", class, own)),
                    if (length(common) > 0L) position(sprintf("coefficient.common.%s", common))),
         log_sigma = position(if (identical(spec$variance, "equal")) "log_sigma.all" else
           paste0("log_sigma.", class)))
  })
  rows <- do.call(rbind, lapply(seq_along(classes), function(index) {
    data.frame(class = classes[index],
               parameter = c(rep("intercept", length(per_class[[index]]$intercept)),
                             rep("coefficient", length(own) + length(common)),
                             "residual_variance"),
               term = c(if (length(per_class[[index]]$intercept) > 0L) "(Intercept)",
                        own, common, NA_character_),
               stringsAsFactors = FALSE)
  }))
  list(rows = rows, classes = per_class, columns = c(own, common))
}

#' Standardized estimates table of a Gaussian mixture regression
#' @param x A fit of [mixture_regression()].
#' @param level The confidence level.
#' @param inference The resolved inference (`theta`, `vcov`, `held`).
#' @return A data frame, one row per class, parameter and standardization:
#'   `class`, `parameter`, `term`, `standardization` (`"stdyx"`, `"stdy"`,
#'   `"std"`), `unstandardized`, `estimate`, `std_error`, `statistic`,
#'   `p_value`, `conf_low`, `conf_high`. Raises `latents_bad_argument` for a
#'   fit without the table.
#' @noRd
.mixture_standardized_table <- function(x, level, inference) {
  if (!.mixture_has_standardized(x)) {
    stop(errorCondition(paste(
      "The standardized table is for a mixture of Gaussian regressions with",
      "`variance = \"varying\"` or \"equal\" and no random effects."),
      class = "latents_bad_argument", call = NULL))
  }
  spec <- x$spec
  theta <- inference$theta
  layout <- .mixture_standardized_layout(spec, names(theta))
  design <- cbind(spec$x, spec$z)[, layout$columns, drop = FALSE]
  p <- ncol(design)
  weights <- spec$row_weights %||% rep(1, nrow(design))
  # Without predictors there is nothing to standardize by.
  moments <- if (p == 0L) matrix(0, 0L, 0L) else
    stats::cov.wt(design, wt = weights / sum(weights), method = "ML")$cov
  n <- sum(weights)
  n_theta <- length(theta)
  kinds <- c("stdyx", "stdy", "std")
  # The three standardizations of every row, stacked: a function of the
  # coefficients and of the lower triangle of the covariates' covariance.
  standardize <- function(point) {
    values <- point[seq_len(n_theta)]
    covariance <- .mixture_unvech(point[n_theta + seq_len(p * (p + 1L) / 2L)], p)
    spread <- sqrt(diag(covariance))
    by_class <- lapply(layout$classes, function(class) {
      slopes <- values[class$slopes]
      residual <- exp(2 * values[[class$log_sigma]])
      total <- residual + sum(slopes * (covariance %*% slopes))
      intercept <- values[class$intercept]
      list(stdyx = c(intercept / sqrt(total), slopes * spread / sqrt(total), residual / total),
           stdy = c(intercept / sqrt(total), slopes / sqrt(total), residual / total),
           std = c(intercept, slopes, residual))
    })
    unlist(lapply(kinds, function(kind) lapply(by_class, `[[`, kind)), use.names = FALSE)
  }
  point <- c(unname(theta), .mixture_vech(moments))
  estimate <- standardize(point)
  # A coefficient the constraints hold is a constant: it carries no error.
  vcov <- inference$vcov
  if (!is.null(inference$held)) {
    vcov[inference$held, ] <- 0
    vcov[, inference$held] <- 0
  }
  pairs <- which(lower.tri(moments, diag = TRUE), arr.ind = TRUE)
  moment_covariance <- outer(seq_len(nrow(pairs)), seq_len(nrow(pairs)), function(a, b) {
    (moments[cbind(pairs[a, 1L], pairs[b, 1L])] * moments[cbind(pairs[a, 2L], pairs[b, 2L])] +
       moments[cbind(pairs[a, 1L], pairs[b, 2L])] * moments[cbind(pairs[a, 2L], pairs[b, 1L])]) / n
  })
  jacobian <- .inference_numeric_jacobian(standardize, point)
  joint <- rbind(cbind(vcov, matrix(0, n_theta, nrow(pairs))),
                 cbind(matrix(0, nrow(pairs), n_theta), moment_covariance))
  std_error <- sqrt(pmax(rowSums((jacobian %*% joint) * jacobian), 0))
  # A value with no sampling variation (a held coefficient left as it is)
  # has no test.
  std_error[std_error == 0] <- NA_real_
  rows <- layout$rows
  unstandardized <- estimate[2L * nrow(rows) + seq_len(nrow(rows))]
  data.frame(class = rep(rows$class, times = length(kinds)),
             parameter = rep(rows$parameter, times = length(kinds)),
             term = rep(rows$term, times = length(kinds)),
             standardization = rep(kinds, each = nrow(rows)),
             unstandardized = rep(unstandardized, times = length(kinds)),
             .inference_wald(estimate, std_error, level),
             stringsAsFactors = FALSE)
}
