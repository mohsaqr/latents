# Binary, ordinal and count indicators of a two-level factor mixture
# (R/factor-mixture-twolevel.R).
#
# Indicator d of person i in cluster j, profile c and class of clusters g has
# the linear value
#
#   v = lambda_wd eta_ij + lambda_bd (alpha_c + b_j),
#
# the second term only with a cluster factor. A binary indicator has
# logit P(u = 2) = v - tau_cgd. An ordinal one has thresholds tau_1, ...,
# tau_(C-1): log P(u = h + 1) / P(u = h) = v - tau_h under
# `ordinal_model = "adjacent"`, logit P(u > h) = v - tau_h under
# "cumulative". A count is Poisson with log mean nu_cgd + v.
#
# The factor eta is summed over the same nodes for every person. At a node the
# log probability of an answer depends on the answer alone, so the log
# probabilities of all the response patterns are the product of the patterns'
# indicator matrix and the table of log probabilities by node, and the scores
# are such products too.

#' Log probabilities of an indicator's categories at given linear values
#' @param linear One value per node.
#' @param thresholds The indicator's thresholds, one fewer than categories.
#' @param cumulative Whether the thresholds are of the cumulative model.
#' @return A list of nodes-by-categories matrices: `log` and its derivatives
#'   in the linear value (`level`), in the first threshold with the gaps held
#'   (`first`) and, in a list, in each further one (`further`): the threshold
#'   itself, or the log of its gap to the one before under the cumulative
#'   model.
#' @noRd
.ftl_categories <- function(linear, thresholds, cumulative) {
  cuts <- length(thresholds)
  nodes <- length(linear)
  if (!cumulative) {
    category <- matrix(0:cuts, nodes, cuts + 1L, byrow = TRUE)
    log <- outer(linear, 0:cuts) - rep(c(0, cumsum(thresholds)), each = nodes)
    log <- log - .latents_log_sum_exp(log)
    probability <- exp(log)
    by_cut <- lapply(seq_len(cuts), function(cut) {
      above <- category >= cut
      rowSums(probability * above) - above
    })
    return(list(log = log, level = category - rowSums(probability * category),
                first = by_cut[[1L]], further = by_cut[-1L]))
  }
  # P(u = h) = F(a) - F(b) = F(a) F(-b) (1 - exp(b - a)) for the logistic F,
  # with a and b the linear value less the thresholds below and above.
  apart <- outer(linear, thresholds, `-`)
  none <- matrix(0, nodes, 1L)
  gaps <- diff(thresholds)
  log <- cbind(none, stats::plogis(apart, log.p = TRUE)) +
    cbind(stats::plogis(-apart, log.p = TRUE), none) +
    rep(c(0, log(-expm1(-gaps)), 0), each = nodes)
  over <- stats::plogis(apart)
  level <- cbind(none, stats::plogis(-apart)) - cbind(over, none)
  further <- lapply(seq_len(cuts)[-1L], function(cut) {
    moved <- matrix(0, nodes, cuts + 1L)
    above <- seq_len(cuts + 1L) > cut
    moved[, above] <- -level[, above]
    moved[, cut] <- over[, cut] + 1 / expm1(gaps[[cut - 1L]])
    gaps[[cut - 1L]] * moved
  })
  list(log = log, level = level, first = -level, further = further)
}

#' The thresholds of one indicator in one cell
#' @param spec,parts The model and its parameters.
#' @param profile,group,item The cell and the indicator.
#' @return A vector; on the search's scale the cumulative model's further
#'   thresholds are held as the logs of the gaps between them.
#' @noRd
.ftl_thresholds <- function(spec, parts, profile, group, item) {
  first <- parts$nu[profile, group, item]
  further <- parts$cut[profile, group, spec$cut_item == item]
  c(first, if (spec$cumulative && !parts$natural) first + cumsum(exp(further)) else further)
}

#' The log probability of every response pattern in one cell
#' @param spec,parts The model and its parameters.
#' @param data Result of `.ftl_data()`.
#' @param profile,group The cell.
#' @param rule Result of `.ftl_rule()` for the person's factor.
#' @param shift The cluster's part of the linear value before its loading:
#'   the profile's factor mean plus the cluster effect.
#' @param derivatives Whether to return `slopes`.
#' @return A list with `a` (one value per pattern) and `slopes`, patterns by
#'   the derivatives of the log probability: in every indicator's linear
#'   value (`level`), in it times the factor (`along`), in the first
#'   thresholds or count intercepts (`first`) and in the further thresholds
#'   (`further`), in that order.
#' @noRd
.ftl_items <- function(spec, parts, data, profile, group, rule, shift, derivatives) {
  eta <- sqrt(parts$psi[[profile]]) * rule$nodes
  linear <- outer(eta, parts$within) + rep(parts$between * shift, each = length(eta))
  chosen <- which(spec$kind != "count")
  counts <- which(spec$kind == "count")
  tables <- lapply(chosen, function(item) {
    .ftl_categories(linear[, item], .ftl_thresholds(spec, parts, profile, group, item),
                    spec$cumulative)
  })
  joint <- if (length(chosen) > 0L) {
    tcrossprod(data$answers, do.call(cbind, lapply(tables, `[[`, "log")))
  } else matrix(0, data$n_patterns, length(eta))
  if (length(counts) > 0L) {
    log_mean <- linear[, counts, drop = FALSE] +
      rep(parts$nu[profile, group, counts], each = length(eta))
    expected <- exp(log_mean)
    joint <- joint + tcrossprod(data$counts, log_mean) -
      tcrossprod(data$counted, expected) - data$log_factorial
  }
  joint <- sweep(joint, 2L, rule$log_weight, "+")
  total <- .latents_log_sum_exp(joint)
  if (!derivatives) return(list(a = total))
  posterior <- exp(joint - total)
  slopes <- matrix(0, data$n_patterns, 3L * spec$d + length(spec$cut_item))
  if (length(chosen) > 0L) {
    level <- do.call(cbind, lapply(tables, `[[`, "level"))
    by_node <- cbind(level, level * eta, do.call(cbind, lapply(tables, `[[`, "first")),
                     do.call(cbind, unlist(lapply(tables, `[[`, "further"), recursive = FALSE)))
    slopes <- ((posterior %*% by_node) * data$answered) %*% data$gather
  }
  if (length(counts) > 0L) {
    level <- data$counts - data$counted * (posterior %*% expected)
    slopes[, counts] <- level
    slopes[, spec$d + counts] <- data$counts * drop(posterior %*% eta) -
      data$counted * (posterior %*% (expected * eta))
    slopes[, 2L * spec$d + counts] <- level
  }
  list(a = total, slopes = slopes)
}

#' Scores of one cell, binary, ordinal and count indicators
#' @param spec,parts The model and its parameters.
#' @param profile,group The cell.
#' @param zero,one Persons by the columns of `.ftl_items()`'s `slopes`: their
#'   sums over the nodes of the cluster effect weighted by the person's
#'   posterior share of the cell, and by that share times the standardized
#'   node. `one` is `NULL` without a cluster factor.
#' @return As `.ftl_gaussian_scores()`.
#' @noRd
.ftl_items_scores <- function(spec, parts, profile, group, zero, one = NULL) {
  at <- spec$index
  items <- seq_len(spec$d)
  level <- zero[, items, drop = FALSE]
  along <- zero[, spec$d + items, drop = FALSE]
  pieces <- list(
    list(at$nu[profile, group, ], zero[, 2L * spec$d + items, drop = FALSE]),
    list(at$cut[profile, group, ], zero[, -seq_len(3L * spec$d), drop = FALSE]),
    list(at$within, along),
    # The factor is sqrt(psi) times the node, so the score of log psi is half
    # the sum of the loadings' own.
    list(at$psi[[profile]], 0.5 * along %*% parts$within))
  if (is.null(one)) return(pieces)
  spread <- one[, items, drop = FALSE]
  c(pieces, list(
    list(at$alpha[[profile]], level %*% parts$between),
    list(at$between, parts$alpha[[profile]] * level + parts$sd * spread),
    list(at$sd, spread %*% parts$between)))
}

#' Binary, ordinal and count indicators as the likelihood reads them
#' @param values Persons by indicators: categories from 0, or counts.
#' @param spec The model.
#' @return A list: `pattern` (each person's response pattern) and, by
#'   pattern, `answers` (an indicator per category), `answered` and `gather`
#'   (which sort the derivatives of `.ftl_items()`), `counts`, `counted` and
#'   `log_factorial`; `y`, the values with the missing ones at a middle one.
#' @noRd
.ftl_item_data <- function(values, spec) {
  key <- do.call(paste, as.data.frame(values))
  first <- !duplicated(key)
  patterns <- unname(values[first, , drop = FALSE])
  chosen <- which(spec$kind != "count")
  counts <- patterns[, spec$kind == "count", drop = FALSE]
  counted <- !is.na(counts)
  counts[!counted] <- 0
  answers <- do.call(cbind, lapply(chosen, function(item) {
    one <- outer(patterns[, item], seq_len(spec$n_categories[[item]]) - 1L, `==`) + 0
    one[is.na(one)] <- 0
    one
  }))
  owner <- rep(chosen, spec$n_categories[chosen])
  further <- lapply(seq_along(spec$cut_item), function(cut) which(owner == spec$cut_item[[cut]]))
  source <- c(rep(seq_along(owner), 3L), unlist(further))
  target <- c(owner, spec$d + owner, 2L * spec$d + owner,
              3L * spec$d + rep(seq_along(further), lengths(further)))
  gather <- matrix(0, length(target), 3L * spec$d + length(further))
  gather[cbind(seq_along(target), target)] <- 1
  middle <- ifelse(spec$kind == "count", colMeans(values, na.rm = TRUE),
                   (spec$n_categories - 1) / 2)
  filled <- values
  filled[is.na(values)] <- rep(middle, each = nrow(values))[is.na(values)]
  list(y = unname(filled), pattern = match(key, key[first]), n_patterns = sum(first),
       answers = answers, answered = answers[, source, drop = FALSE], gather = gather,
       counts = counts, counted = counted + 0, log_factorial = rowSums(lgamma(counts + 1)))
}

#' Starting thresholds and count intercepts from the persons of every cell
#' @param spec,data The model and its data.
#' @param cell Each person's cell, `(group - 1) * n_profiles + profile`.
#' @return A list with `nu` and `cut`, on the search's scale.
#' @noRd
.ftl_item_starts <- function(spec, data, cell) {
  k <- spec$n_profiles
  g <- spec$n_group_classes
  nu <- array(0, c(k, g, spec$d))
  cut <- array(0, c(k, g, length(spec$cut_item)))
  invisible(lapply(seq_len(spec$d), function(item) {
    y <- data$y[, item]
    invisible(lapply(seq_len(k * g), function(one) {
      own <- if (any(cell == one)) y[cell == one] else y
      at <- cbind((one - 1L) %% k + 1L, (one - 1L) %/% k + 1L)
      if (spec$kind[[item]] == "count") {
        nu[cbind(at, item)] <<- log(mean(own) + 0.1)
        return(NULL)
      }
      size <- spec$n_categories[[item]]
      if (size == 2L) {
        nu[cbind(at, item)] <<- -1.3 * stats::qlogis(min(max(mean(own), 0.05), 0.95))
        return(NULL)
      }
      # Half an answer in every category keeps the thresholds finite.
      share <- tabulate(round(own) + 1L, size) + 0.5
      share <- share / sum(share)
      thresholds <- if (spec$cumulative) {
        above <- rev(cumsum(rev(share)))[-1L]
        -1.3 * stats::qlogis(pmin(pmax(above, 0.05), 0.95))
      } else log(share[-size] / share[-1L])
      nu[cbind(at, item)] <<- thresholds[[1L]]
      mine <- which(spec$cut_item == item)
      cut[cbind(at[rep(1L, length(mine)), , drop = FALSE], mine)] <<-
        if (spec$cumulative) log(pmax(diff(thresholds), 0.1)) else thresholds[-1L]
    }))
  }))
  list(nu = nu, cut = cut)
}

#' The distribution of every indicator in every cell
#'
#' Over the person's factor and the cluster factor, whose sum is normal in the
#' linear value, at the average of the covariates' effects.
#' @param spec,parts The model and its parameters, on the reported scale.
#' @param rule A rule for a standard normal variable.
#' @return A data frame with `profile`, `group`, `item`, `category` (`NA` for
#'   a binary indicator, whose higher answer is given, and a count) and
#'   `estimate` (a probability, or the mean of a count).
#' @noRd
.ftl_distributions <- function(spec, parts, rule) {
  cells <- expand.grid(item = seq_len(spec$d), profile = seq_len(spec$n_profiles),
                       group = seq_len(spec$n_group_classes))
  do.call(rbind, lapply(seq_len(nrow(cells)), function(row) {
    item <- cells$item[[row]]
    profile <- cells$profile[[row]]
    group <- cells$group[[row]]
    spread <- parts$within[[item]]^2 * parts$psi[[profile]] +
      parts$between[[item]]^2 * parts$sd^2
    centre <- parts$between[[item]] * parts$alpha[[profile]]
    found <- function(category, estimate) {
      data.frame(profile = profile, group = group, item = item, category = category,
                 estimate = estimate)
    }
    if (spec$kind[[item]] == "count") {
      return(found(NA_integer_, exp(parts$nu[profile, group, item] + centre + spread / 2)))
    }
    table <- .ftl_categories(centre + sqrt(spread) * rule$nodes,
                             .ftl_thresholds(spec, parts, profile, group, item),
                             spec$cumulative)$log
    probability <- drop(exp(rule$log_weight) %*% exp(table))
    if (spec$kind[[item]] == "binary") return(found(NA_integer_, probability[[2L]]))
    found(seq_along(probability), probability)
  }))
}
