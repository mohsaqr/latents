# Tests of a Gaussian profile model on the skewness and kurtosis of its
# indicators: the sample statistics against their distribution in samples
# drawn from the fitted mixture (Mardia 1970; Mplus TECH13), each from its own
# draw of the parameters. The verb is goodness_of_fit() (R/goodness-of-fit.R).

#' The skewness and kurtosis tests of a profile model
#'
#' @param x A profile fit with continuous indicators only.
#' @param iter Number of samples drawn; `0` gives the statistics alone.
#' @param seed `NULL` or a seed.
#' @return The table documented in [goodness_of_fit()].
#' @noRd
.latents_moment_tests <- function(x, iter, seed) {
  verb <- "goodness_of_fit"
  if (.latents_is_weighted(x)) .latents_refuse_weights(sprintf("%s()", verb))
  parts <- .latents_moment_parts(x, verb)
  if (.latents_has_design(x)) {
    stop(errorCondition(paste(
      "goodness_of_fit() is not available for this fit: `strata` and `fpc`",
      "define a design-based variance, and samples drawn from the model do not",
      "follow the design."), class = "latents_unsupported_fit_statistic", call = NULL))
  }
  if (.latents_posterior_mode(x$prior)) {
    stop(errorCondition(paste(
      "goodness_of_fit() compares the data with a maximum-likelihood fit; this",
      "fit is estimated at a posterior mode (`prior`). Refit without `prior`."),
      class = "latents_unsupported_prior", call = NULL))
  }
  if (!isTRUE(x$converged)) {
    stop(errorCondition(paste(
      "goodness_of_fit() compares the data with a fitted model, and this fit",
      "did not converge; refit it with a larger `max_iter`."),
      class = "latents_no_converge", call = NULL))
  }
  table <- .latents_shape_tests(length(parts$continuous), parts$continuous)
  table$value <- .latents_shape_statistics(parts$y)
  table[c("bootstrap_mean", "bootstrap_sd", "bootstrap_p")] <- NA_real_
  table$n_valid <- NA_integer_
  if (iter > 0L) {
    design <- .latents_simulate_design(x)
    draw_parameters <- .latents_parameter_drawer(x)
    .latents_local_seed(seed)
    drawn <- vapply(seq_len(iter), function(i) {
      model <- draw_parameters()
      if (is.null(model)) return(rep(NA_real_, nrow(table)))
      sample <- .latents_simulate_once(model, design)$data[parts$continuous]
      .latents_shape_statistics(as.matrix(sample)[parts$keep, , drop = FALSE])
    }, numeric(nrow(table)))
    drawn <- matrix(drawn, nrow = nrow(table))
    drawn <- drawn[, !is.na(drawn[1L, ]), drop = FALSE]
    valid <- ncol(drawn)
    enough <- 2L * valid >= iter
    if (valid < iter) {
      warning(warningCondition(sprintf(paste(
        "%d of %d samples could not be drawn: the estimates are so uncertain",
        "that nearly every draw of them has a variance or class size at or",
        "below zero%s"), iter - valid, iter,
        if (enough) sprintf("; the p-values use the %d valid samples.", valid) else
          "; fewer than half are valid, so the p-values are NA."),
        class = "latents_failed_replicates", call = NULL))
    }
    table$n_valid <- valid
    if (enough) {
      table$bootstrap_mean <- rowMeans(drawn)
      table$bootstrap_sd <- apply(drawn, 1L, stats::sd)
      tail <- pmin(rowSums(drawn <= table$value), rowSums(drawn >= table$value))
      table$bootstrap_p <- pmin(1, 2 * (1 + tail) / (valid + 1))
    }
  }
  .latents_table(table, title = sprintf(
    "Skewness and kurtosis of %d indicators against the fitted mixture, N = %d",
    length(parts$continuous), nrow(parts$y)))
}

#' The tests a number of indicators has, one row each
#'
#' All indicators together, each alone, and each pair. With one indicator
#' only its own tests; with two, the pair is the multivariate test.
#' @param p Number of indicators.
#' @param names Their names.
#' @return A data frame: `statistic`, `level`, `indicator_1`, `indicator_2`.
#' @noRd
.latents_shape_tests <- function(p, names) {
  pairs <- .latents_shape_pairs(p)
  one <- function(statistic) {
    rbind(
      if (p > 1L) data.frame(statistic = statistic, level = "multivariate",
                             indicator_1 = NA_character_, indicator_2 = NA_character_),
      data.frame(statistic = statistic, level = "univariate", indicator_1 = names,
                 indicator_2 = NA_character_),
      if (ncol(pairs) > 0L) data.frame(statistic = statistic, level = "bivariate",
                                       indicator_1 = names[pairs[1L, ]],
                                       indicator_2 = names[pairs[2L, ]]))
  }
  rbind(one("skewness"), one("kurtosis"))
}

#' The pairs tested apart from the multivariate test
#' @param p Number of indicators.
#' @return A two-row integer matrix, no columns for fewer than three.
#' @noRd
.latents_shape_pairs <- function(p) {
  if (p < 3L) return(matrix(integer(), nrow = 2L))
  utils::combn(p, 2L)
}

#' The statistics of one data matrix, in the order of `.latents_shape_tests()`
#' @param y A complete numeric matrix.
#' @return A numeric vector.
#' @noRd
.latents_shape_statistics <- function(y) {
  p <- ncol(y)
  pairs <- .latents_shape_pairs(p)
  own <- .latents_weighted_shape(y, rep(1, nrow(y)))
  sets <- c(if (p > 1L) list(seq_len(p)), lapply(seq_len(ncol(pairs)), \(j) pairs[, j]))
  mardia <- vapply(sets, \(set) .latents_mardia(y[, set, drop = FALSE]), numeric(2L))
  mardia <- matrix(mardia, nrow = 2L)
  all_indicators <- seq_len(as.integer(p > 1L))
  two <- setdiff(seq_len(ncol(mardia)), all_indicators)
  unname(c(mardia[1L, all_indicators], own$skewness, mardia[1L, two],
           mardia[2L, all_indicators], own$kurtosis, mardia[2L, two]))
}

#' Mardia's multivariate skewness and kurtosis
#'
#' `b1 = sum_ij (z_i'z_j)^3 / n^2` and `b2 = sum_i (z_i'z_i)^2 / n` on data
#' whitened by the maximum-likelihood covariance. `b1` is computed as the
#' sum of the squared third moments of the whitened columns, which is the
#' same number without the n by n matrix of the double sum.
#' @param y A complete numeric matrix.
#' @return `c(skewness, kurtosis)`.
#' @noRd
.latents_mardia <- function(y) {
  n <- nrow(y)
  centred <- sweep(y, 2L, colMeans(y), "-")
  root <- chol(crossprod(centred) / n)
  z <- t(backsolve(root, t(centred), transpose = TRUE))
  third <- vapply(seq_len(ncol(z)), \(k) sum((crossprod(z * z[, k], z) / n)^2), numeric(1))
  c(skewness = sum(third), kurtosis = mean(rowSums(z^2)^2))
}

#' Draw the parameters of a profile fit from their sampling distribution
#'
#' The estimates are the mean and their observed-information covariance the
#' variance of a normal distribution, on the natural scale of the inference
#' table (means, variances or covariances, class sizes or membership logits).
#' Without this step the simulated samples would treat the estimates as the
#' true values, and vary too little. A draw outside the parameter space (a
#' covariance matrix that is not positive definite, a class size outside 0 to
#' 1) is drawn again, up to 100 times.
#' @param x A profile fit with continuous indicators only.
#' @return A function without arguments that returns `x` with drawn
#'   parameters, or `NULL` when no draw was admissible. Raises
#'   `latents_singular_information` when the fit has no covariance matrix.
#' @noRd
.latents_parameter_drawer <- function(x) {
  inference <- parameter_inference(x, vcov_type = "observed")
  covariance <- attr(inference, "covariance")
  rows <- as.data.frame(inference)
  stopifnot("one covariance row per parameter" = nrow(covariance) == nrow(rows))
  decomposition <- eigen(covariance, symmetric = TRUE)
  # Equal, pooled and summing-to-one parameters make the matrix singular.
  root <- decomposition$vectors %*% diag(sqrt(pmax(decomposition$values, 0)),
                                         nrow = nrow(covariance))
  function() {
    attempt <- function(remaining) {
      if (remaining == 0L) return(NULL)
      values <- rows$estimate + drop(root %*% stats::rnorm(nrow(covariance)))
      .latents_with_parameters(x, rows, values) %||% attempt(remaining - 1L)
    }
    attempt(100L)
  }
}

#' A profile fit with other parameter values
#' @param x A profile fit with continuous indicators only.
#' @param rows Its inference table: `outcome`, `term`, `parameter`, `level`.
#' @param values One value per row.
#' @return `x` with its means, variances, covariances and class sizes (or
#'   membership coefficients) replaced, or `NULL` when they are inadmissible.
#' @noRd
.latents_with_parameters <- function(x, rows, values) {
  profiles <- sprintf("profile_%d", seq_len(x$n_profiles))
  # The entries of one profile's parameter; "shared" holds for every profile.
  entries <- function(parameter, profile) {
    chosen <- rows$parameter == parameter & rows$level == "measurement" &
      rows$outcome %in% c(profile, "shared")
    stats::setNames(values[chosen], rows$term[chosen])
  }
  indicators <- colnames(x$means)
  means <- do.call(rbind, lapply(profiles, \(p) unname(entries("mean", p)[indicators])))
  x$means[] <- means
  if (is.null(x$covariances)) {
    x$variances[] <- do.call(rbind, lapply(
      profiles, \(p) unname(entries("variance", p)[indicators])))
    if (any(x$variances <= 0)) return(NULL)
  } else {
    drawn <- lapply(profiles, function(p) {
      cells <- entries("covariance", p)
      outer(indicators, indicators, Vectorize(function(a, b) {
        at <- match(c(paste(a, b, sep = ":"), paste(b, a, sep = ":")), names(cells))
        unname(cells[at[!is.na(at)][[1L]]])
      }))
    })
    smallest <- vapply(drawn, \(s) min(eigen(s, TRUE, only.values = TRUE)$values), numeric(1))
    if (any(smallest <= 0)) return(NULL)
    x$covariances[] <- unlist(drawn)
    x$variances[] <- do.call(rbind, lapply(drawn, diag))
  }
  level_values <- function(level) values[rows$level == level]
  if (inherits(x, "multilpa_covariates")) {
    # One column per class but the last, one row per term.
    x$profile_coefficients[] <- .latents_coefficient_cells(
      rows, values, "profile", x$profile_coefficients)
    x$group_coefficients[] <- .latents_coefficient_cells(
      rows, values, "group", x$group_coefficients)
    return(x)
  }
  # Rows run over the profiles within each group class.
  sizes <- rows[rows$level == "profile", , drop = FALSE]
  cell <- cbind(match(sizes$term, sprintf("group_class_%d", seq_len(nrow(x$profile_probabilities)))),
                match(sizes$outcome, profiles))
  stopifnot("every class size has its cell" = !anyNA(cell) &&
              nrow(cell) == length(x$profile_probabilities))
  x$profile_probabilities[cell] <- level_values("profile")
  x$group_probabilities[] <- level_values("group")
  if (any(x$profile_probabilities < 0) || any(x$group_probabilities < 0)) return(NULL)
  x
}

#' The membership coefficients of one level, in the shape the fit holds them
#' @param rows,values As in `.latents_with_parameters()`.
#' @param level `"profile"` or `"group"`.
#' @param current The fit's coefficient matrix: terms by classes.
#' @return A matrix of the same shape.
#' @noRd
.latents_coefficient_cells <- function(rows, values, level, current) {
  if (length(current) == 0L) return(current)
  chosen <- which(rows$level == level)
  cell <- cbind(match(rows$term[chosen], rownames(current)),
                match(rows$outcome[chosen], colnames(current)))
  stopifnot("every coefficient has its cell" = !anyNA(cell) && nrow(cell) == length(current))
  current[cell] <- values[chosen]
  current
}
