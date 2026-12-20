# Statistics of a set of completed data sets, for test-impute-from.R and for
# fixtures/make-impute-from-latentgold.R (which computes the same statistics
# from Latent GOLD's imputations). Base R only; no package code.
#
# For every indicator v with missing values, over the rows where v is missing:
#   share_<c>   the share of imputed values equal to category c (categorical v,
#               every category but the first);
#   mean, square  the mean of the imputed values and of their squares
#               (continuous v);
#   cross_<w>   the mean of (imputed v) x (observed w) over the rows where v is
#               missing and w observed, for every other indicator w
#               (categories as their numbers 1, 2, ...).
# Each is computed in every completed data set; `mean` and `sd` are its mean
# and standard deviation over the data sets, `m` their number.

#' Statistics of the imputed cells of completed data sets
#'
#' @param sets A list of completed data frames, rows as in `data`.
#' @param data The incomplete data frame (numeric columns; categories 1, 2, ...).
#' @param categorical Names of the categorical indicators.
#' @param continuous Names of the continuous indicators.
#' @return A data frame: `statistic` (`<v>.<name>`), `mean`, `sd`, `m`.
impute_statistics <- function(sets, data, categorical = character(), continuous = character()) {
  vars <- c(categorical, continuous)
  stopifnot("`sets` is a list of data frames with the indicators" =
              is.list(sets) && all(vapply(sets, function(set) all(vars %in% names(set)), logical(1))),
            "`data` has the indicators" = all(vars %in% names(data)))
  incomplete <- vars[vapply(vars, function(v) anyNA(data[[v]]), logical(1))]
  one_set <- function(set) {
    unlist(lapply(incomplete, function(v) {
      rows <- which(is.na(data[[v]]))
      drawn <- as.numeric(set[[v]][rows])
      own <- if (v %in% categorical) {
        categories <- sort(unique(stats::na.omit(data[[v]])))[-1L]
        stats::setNames(vapply(categories, function(category) mean(drawn == category), numeric(1)),
                        sprintf("%s.share_%s", v, categories))
      } else {
        stats::setNames(c(mean(drawn), mean(drawn^2)), sprintf("%s.%s", v, c("mean", "square")))
      }
      cross <- vapply(setdiff(vars, v), function(w) {
        observed <- !is.na(data[[w]][rows])
        mean(drawn[observed] * as.numeric(data[[w]][rows][observed]))
      }, numeric(1))
      c(own, stats::setNames(cross, sprintf("%s.cross_%s", v, setdiff(vars, v))))
    }))
  }
  values <- vapply(sets, one_set, one_set(sets[[1L]]))
  data.frame(statistic = rownames(values), mean = unname(rowMeans(values)),
             sd = unname(apply(values, 1L, stats::sd)), m = length(sets),
             row.names = NULL, stringsAsFactors = FALSE)
}

#' The expectation of the statistics under a latent class model's parameters
#'
#' Written from the model's definition: the posterior of the classes given a
#' row's observed values (local independence), then the class-conditional
#' expectation of the missing value. The expectation of what
#' `impute_statistics()` averages when every data set is drawn from these
#' parameters.
#'
#' @param data The incomplete data frame.
#' @param sizes Class sizes.
#' @param probabilities Named list, per categorical indicator a classes x
#'   categories matrix of response probabilities (columns in category order).
#' @param means,variances Classes x continuous-indicator matrices with column
#'   names.
#' @return A named vector, names as `impute_statistics()$statistic`.
impute_expectation <- function(data, sizes, probabilities = list(), means = NULL, variances = NULL) {
  categorical <- names(probabilities)
  continuous <- colnames(means)
  vars <- c(categorical, continuous)
  classes <- seq_along(sizes)
  # Density of each row's observed value of each indicator in each class; 1 where missing.
  density <- function(v) {
    values <- data[[v]]
    by_class <- vapply(classes, function(k) {
      if (v %in% categorical) {
        probabilities[[v]][k, match(values, sort(unique(stats::na.omit(values))))]
      } else stats::dnorm(values, means[k, v], sqrt(variances[k, v]))
    }, numeric(nrow(data)))
    replace(by_class, is.na(by_class), 1)
  }
  densities <- lapply(stats::setNames(vars, vars), density)
  joint <- Reduce(`*`, densities) * rep(sizes, each = nrow(data))
  posterior <- joint / rowSums(joint)
  incomplete <- vars[vapply(vars, function(v) anyNA(data[[v]]), logical(1))]
  unlist(lapply(incomplete, function(v) {
    rows <- which(is.na(data[[v]]))
    post <- posterior[rows, , drop = FALSE]
    if (v %in% categorical) {
      categories <- sort(unique(stats::na.omit(data[[v]])))
      shares <- post %*% probabilities[[v]]
      own <- stats::setNames(colMeans(shares)[-1L], sprintf("%s.share_%s", v, categories[-1L]))
      conditional <- drop(shares %*% categories)
    } else {
      conditional <- drop(post %*% means[, v])
      own <- stats::setNames(c(mean(conditional), mean(post %*% (means[, v]^2 + variances[, v]))),
                             sprintf("%s.%s", v, c("mean", "square")))
    }
    cross <- vapply(setdiff(vars, v), function(w) {
      observed <- !is.na(data[[w]][rows])
      mean(conditional[observed] * as.numeric(data[[w]][rows][observed]))
    }, numeric(1))
    c(own, stats::setNames(cross, sprintf("%s.cross_%s", v, setdiff(vars, v))))
  }))
}
