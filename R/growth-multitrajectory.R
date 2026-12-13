# The Gaussian block of a mixture regression with several outcomes: the
# multivariate normal part of a parallel-process (multi-trajectory) growth
# mixture and of a regression mixture with correlated Gaussian residuals.
#
# The Gaussian outcomes of one unit (a person; a row when every row has its
# own class) are stacked, y_i = (y_i1', ..., y_iB')'. In class k
#
#   y_i = eta_ik + Z_i b_i + e_i,   b_i ~ N(0, G_k),   e_i ~ N(0, R_ik),
#
# with eta the outcomes' own linear predictors, Z_i the block-diagonal design
# of the outcomes' random effects (outcome b's columns are zero on the rows
# of the others), G_k their covariance matrix (block diagonal over the
# outcomes, or with free covariances between the processes) and R_ik the
# residual covariance: diagonal, or with a covariance between two outcomes
# measured on the same occasion (the same row of the data). The unit's
# density is the normal density with covariance V_ik = Z_i G_k Z_i' + R_ik.
# Without a residual covariance R is diagonal, one variance per "residual
# unit": an outcome, or each occasion of an outcome with occasion-specific
# residual variances (`occasion`, Muthen and Shedden 1999; Mplus's default
# for a growth mixture).
#
# Units with the same rows (outcomes, occasions and random-effect design)
# share V, so they are evaluated together: one Cholesky factor per pattern
# and class.
#
# Covariance matrices are parameterized by their Cholesky factors with a
# logarithmic diagonal, so every packed vector is a valid model; a factor's
# diagonal on its floor is a boundary estimate.
#
# References: Verbeke, G., & Lesaffre, E. (1996). A linear mixed-effects
# model with heterogeneity in the random-effects population. Journal of the
# American Statistical Association, 91, 217-221. Muthen, B., & Shedden, K.
# (1999). Finite mixture modeling with mixture outcomes using the EM
# algorithm. Biometrics, 55, 463-469. Nagin, D. S., Jones, B. L., Passos,
# V. L., & Tremblay, R. E. (2018). Group-based multi-trajectory modeling.
# Statistical Methods in Medical Research, 27, 2015-2023.

#' Build the Gaussian block of a multivariate mixture regression
#'
#' @param members The Gaussian outcomes' specifications, each with
#'   `unit_index`, `kept_rows` (the rows of the data, the occasions),
#'   `random_design` (or `NULL`), `variance`, `min_variance` and `name`; a
#'   member with occasion-specific residual variances also `occasion`
#'   (`levels`, `index` per row, `labels`, `by_class`).
#' @param n_units Number of units of the mixture.
#' @param n_classes Number of classes.
#' @param residual_covariance `"none"`, `"equal"` or `"varying"`.
#' @param random_covariance `"varying"` or `"equal"`.
#' @param random_diagonal Whether the random effects are uncorrelated.
#' @param cross Whether random effects of different outcomes covary.
#' @return A list: the stacked rows (`member`, `position`, `unit`, `sigma`:
#'   the row's residual unit), each member's place in them (`at`), the
#'   random-effect design `z` and its labels, the `patterns`, the residual
#'   units (`n_sigma`, `sigma_member`, `sigma_label`, `sigma_occasion`), the
#'   free elements of the factors (`g_free`, `sigma_free`) and the sharing of
#'   each across classes.
#' @noRd
.mtraj_block <- function(members, n_units, n_classes, residual_covariance,
                         random_covariance, random_diagonal, cross) {
  sizes <- vapply(members, function(member) member$n, integer(1))
  n_random <- vapply(members, function(member) {
    if (is.null(member$random_design)) 0L else ncol(member$random_design)
  }, integer(1))
  ends <- cumsum(n_random)
  starts <- ends - n_random
  # The residual units: one per outcome, or one per occasion of an outcome
  # with occasion-specific residual variances (never with a residual
  # covariance between outcomes, whose matrix is over the outcomes).
  full_sigma <- !identical(residual_covariance, "none")
  n_levels <- vapply(members, function(member) {
    if (is.null(member$occasion) || full_sigma) 1L else length(member$occasion$levels)
  }, integer(1))
  sigma_offset <- cumsum(n_levels) - n_levels
  sigma_member <- rep(seq_along(members), n_levels)
  by_occasion <- !full_sigma & !vapply(members, function(member) {
    is.null(member$occasion)
  }, logical(1))
  sigma_occasion <- unlist(lapply(seq_along(members), function(b) {
    if (by_occasion[[b]]) members[[b]]$occasion$labels else NA_character_
  }), use.names = FALSE)
  stacked <- data.frame(
    member = rep(seq_along(members), sizes),
    position = unlist(lapply(sizes, seq_len), use.names = FALSE),
    unit = unlist(lapply(members, `[[`, "unit_index"), use.names = FALSE),
    occasion = unlist(lapply(members, `[[`, "kept_rows"), use.names = FALSE),
    sigma = unlist(lapply(seq_along(members), function(b) {
      sigma_offset[[b]] + if (by_occasion[[b]]) members[[b]]$occasion$index else
        rep(1L, sizes[[b]])
    }), use.names = FALSE))
  z <- matrix(0, nrow(stacked), sum(n_random))
  filled <- lapply(seq_along(members), function(b) {
    if (n_random[[b]] == 0L) return(NULL)
    list(rows = which(stacked$member == b), columns = starts[[b]] + seq_len(n_random[[b]]),
         values = members[[b]]$random_design)
  })
  z <- Reduce(function(design, piece) {
    if (is.null(piece)) return(design)
    design[piece$rows, piece$columns] <- piece$values
    design
  }, filled, z)
  random_member <- rep(seq_along(members), n_random)
  random_term <- unlist(lapply(members, function(member) {
    colnames(member$random_design)
  }), use.names = FALSE) %||% character()
  ordering <- order(stacked$unit, stacked$occasion, stacked$member)
  stacked <- stacked[ordering, , drop = FALSE]
  z <- z[ordering, , drop = FALSE]
  rownames(stacked) <- NULL
  unit_rows <- split(seq_len(nrow(stacked)), stacked$unit)
  # A unit's pattern: which outcomes it has on which of its occasions, and
  # the random-effect design of those rows, bit for bit ("%a" prints a double
  # exactly): units share a factor only when their designs are identical.
  keys <- vapply(unit_rows, function(rows) {
    occasion <- match(stacked$occasion[rows], unique(stacked$occasion[rows]))
    paste(c(stacked$member[rows], occasion, if (any(by_occasion)) stacked$sigma[rows],
            sprintf("%a", z[rows, ])), collapse = "|")
  }, character(1))
  pattern_units <- split(seq_along(unit_rows), match(keys, unique(keys)))
  patterns <- lapply(pattern_units, function(index) {
    rows <- do.call(rbind, unit_rows[index])
    first <- rows[1L, ]
    occasion <- match(stacked$occasion[first], unique(stacked$occasion[first]))
    list(units = as.integer(names(unit_rows)[index]), rows = rows,
         z = z[first, , drop = FALSE], member = stacked$member[first],
         sigma = stacked$sigma[first], same = outer(occasion, occasion, "=="))
  })
  n_members <- length(members)
  member_names <- vapply(members, `[[`, character(1), "name")
  member_shared <- vapply(members, function(member) {
    if (is.null(member$occasion)) identical(member$variance, "equal") else
      !isTRUE(member$occasion$by_class)
  }, logical(1))
  g_free <- lower.tri(diag(sum(n_random)), diag = TRUE)
  if (isTRUE(random_diagonal)) g_free <- g_free & row(g_free) == col(g_free)
  if (!isTRUE(cross)) g_free <- g_free & outer(random_member, random_member, "==")
  # The floor of a factor's diagonal, in the units of its outcome: the
  # residual variance's floor, over the mean square of the design column.
  floors <- vapply(members, `[[`, numeric(1), "min_variance")
  column_square <- pmax(colMeans(z^2) * nrow(z) /
                          pmax(tabulate(stacked$member, n_members)[random_member], 1),
                        .Machine$double.xmin)
  member_scale <- vapply(members, function(member) {
    spread <- stats::sd(member$y)
    if (is.finite(spread) && spread > 0) spread else 1
  }, numeric(1))
  list(members = vapply(members, `[[`, character(1), "name"),
       n_members = n_members, n_units = n_units, n_classes = n_classes,
       stacked = stacked,
       at = lapply(seq_len(n_members), function(b) which(stacked$member == b)),
       position = lapply(seq_len(n_members), function(b) {
         stacked$position[stacked$member == b]
       }),
       z = z, n_random = sum(n_random), random_member = random_member,
       random_term = random_term,
       random_label = paste(vapply(members, `[[`, character(1), "name")[random_member],
                            random_term, sep = ":")[seq_along(random_term)],
       patterns = unname(patterns),
       g_free = g_free, g_shared = identical(random_covariance, "equal"),
       full_sigma = full_sigma,
       sigma_free = lower.tri(diag(n_members), diag = TRUE),
       sigma_shared = if (full_sigma) identical(residual_covariance, "equal") else
         member_shared[sigma_member],
       n_sigma = length(sigma_member), sigma_member = sigma_member,
       sigma_occasion = sigma_occasion,
       sigma_label = ifelse(is.na(sigma_occasion), member_names[sigma_member],
                            sprintf("%s@occasion_%d", member_names[sigma_member],
                                    seq_along(sigma_member) - sigma_offset[sigma_member])),
       sigma_floor = 0.5 * log(floors),
       g_floor = 0.5 * log(floors[random_member] / column_square),
       # The units of each outcome (its standard deviation) and of each random
       # effect (the outcome's, over the root mean square of its design
       # column): the scales the optimizer works in.
       member_scale = member_scale,
       random_scale = member_scale[random_member] / sqrt(column_square),
       random_covariance = random_covariance, random_diagonal = isTRUE(random_diagonal),
       cross = isTRUE(cross), residual_covariance = residual_covariance)
}

#' Free elements of a Cholesky factor, with a logarithmic diagonal
#' @param matrix A covariance matrix.
#' @param free Logical matrix of the factor's free elements (lower triangle).
#' @return The free elements, column by column.
#' @noRd
.mtraj_factor_pack <- function(matrix, free) {
  if (nrow(matrix) == 0L) return(numeric())
  factor <- t(chol(matrix))
  diag(factor) <- log(diag(factor))
  factor[free]
}

#' Covariance matrix and factor from the free elements of its factor
#' @param values The free elements.
#' @param free Logical matrix of the factor's free elements.
#' @return A list of the `factor` and the `matrix`.
#' @noRd
.mtraj_factor_unpack <- function(values, free) {
  factor <- matrix(0, nrow(free), ncol(free))
  factor[free] <- values
  diag(factor) <- exp(diag(factor))
  list(factor = factor, matrix = tcrossprod(factor))
}

#' Names of the packed block parameters of one class (or of all)
#' @noRd
.mtraj_names <- function(block, class_label, which = c("sigma", "g")) {
  which <- match.arg(which)
  if (identical(which, "g")) {
    at <- which(block$g_free, arr.ind = TRUE)
    return(if (nrow(at) == 0L) character() else sprintf(
      "random_cholesky.%s.%s.%s", class_label, block$random_label[at[, 1L]],
      block$random_label[at[, 2L]]))
  }
  at <- which(block$sigma_free, arr.ind = TRUE)
  sprintf("residual_cholesky.%s.%s.%s", class_label, block$members[at[, 1L]],
          block$members[at[, 2L]])
}

#' Pack the block's covariance parameters
#'
#' Residual standard deviations as `log_sigma.<outcome>.<class>` (or `.all`
#' when the classes share one; `<outcome>@occasion_<t>` for an occasion's
#' own), or with a residual covariance the factor of
#' the residual covariance matrix; then the factor of the random effects'
#' covariance matrix.
#' @param block The block.
#' @param values A list of `sigma` and `g`, each a list of one matrix per
#'   class.
#' @return A named numeric vector.
#' @noRd
.mtraj_pack <- function(block, values) {
  classes <- paste0("class_", seq_len(block$n_classes))
  sigma <- if (block$full_sigma) {
    used <- if (block$sigma_shared) 1L else seq_len(block$n_classes)
    unlist(lapply(used, function(k) {
      stats::setNames(.mtraj_factor_pack(values$sigma[[k]], block$sigma_free),
                      .mtraj_names(block, if (block$sigma_shared) "all" else classes[[k]]))
    }))
  } else {
    unlist(lapply(seq_len(block$n_sigma), function(b) {
      variances <- vapply(values$sigma, function(matrix) matrix[b, b], numeric(1))
      if (block$sigma_shared[[b]]) {
        stats::setNames(0.5 * log(variances[[1L]]),
                        sprintf("log_sigma.%s.all", block$sigma_label[[b]]))
      } else stats::setNames(0.5 * log(variances),
                             sprintf("log_sigma.%s.%s", block$sigma_label[[b]], classes))
    }))
  }
  g <- if (block$n_random == 0L) numeric() else {
    used <- if (block$g_shared) 1L else seq_len(block$n_classes)
    unlist(lapply(used, function(k) {
      stats::setNames(.mtraj_factor_pack(values$g[[k]], block$g_free),
                      .mtraj_names(block, if (block$g_shared) "all" else classes[[k]], "g"))
    }))
  }
  c(sigma, g)
}

#' Unpack the block's covariance parameters
#' @param block The block.
#' @param theta The packed vector of `.mtraj_pack()`.
#' @return A list of `sigma` and `g` (one matrix per class) and of their
#'   factors `sigma_factor` and `g_factor`.
#' @noRd
.mtraj_unpack <- function(block, theta) {
  k <- block$n_classes
  position <- 0L
  take <- function(count) {
    values <- theta[position + seq_len(count)]
    position <<- position + count
    unname(values)
  }
  if (block$full_sigma) {
    count <- sum(block$sigma_free)
    pieces <- lapply(seq_len(if (block$sigma_shared) 1L else k), function(index) {
      .mtraj_factor_unpack(take(count), block$sigma_free)
    })
    pieces <- pieces[if (block$sigma_shared) rep(1L, k) else seq_len(k)]
    sigma <- lapply(pieces, `[[`, "matrix")
    sigma_factor <- lapply(pieces, `[[`, "factor")
  } else {
    log_sd <- vapply(seq_len(block$n_sigma), function(b) {
      if (block$sigma_shared[[b]]) rep(take(1L), k) else take(k)
    }, numeric(k))
    log_sd <- matrix(log_sd, k, block$n_sigma)
    sigma <- lapply(seq_len(k), function(index) {
      diag(exp(2 * log_sd[index, ]), block$n_sigma)
    })
    sigma_factor <- lapply(seq_len(k), function(index) {
      diag(exp(log_sd[index, ]), block$n_sigma)
    })
  }
  if (block$n_random == 0L) {
    g <- rep(list(matrix(0, 0L, 0L)), k)
    g_factor <- g
  } else {
    count <- sum(block$g_free)
    pieces <- lapply(seq_len(if (block$g_shared) 1L else k), function(index) {
      .mtraj_factor_unpack(take(count), block$g_free)
    })
    pieces <- pieces[if (block$g_shared) rep(1L, k) else seq_len(k)]
    g <- lapply(pieces, `[[`, "matrix")
    g_factor <- lapply(pieces, `[[`, "factor")
  }
  stopifnot("the block parameters must be consumed exactly" = position == length(theta))
  list(sigma = sigma, g = g, sigma_factor = sigma_factor, g_factor = g_factor)
}

#' Lower bounds of the packed block parameters
#'
#' A logarithmic diagonal of a factor (and a logarithmic residual standard
#' deviation) is bounded below by its floor; nothing else is bounded.
#' @param block The block.
#' @return One bound per packed coordinate, in `.mtraj_pack()` order.
#' @noRd
.mtraj_lower <- function(block) {
  k <- block$n_classes
  sigma <- if (block$full_sigma) {
    bound <- matrix(-Inf, block$n_members, block$n_members)
    diag(bound) <- block$sigma_floor
    rep(bound[block$sigma_free], if (block$sigma_shared) 1L else k)
  } else unlist(lapply(seq_len(block$n_sigma), function(b) {
    rep(block$sigma_floor[[block$sigma_member[[b]]]], if (block$sigma_shared[[b]]) 1L else k)
  }))
  g <- if (block$n_random == 0L) numeric() else {
    bound <- matrix(-Inf, block$n_random, block$n_random)
    diag(bound) <- block$g_floor
    rep(bound[block$g_free], if (block$g_shared) 1L else k)
  }
  c(sigma, g)
}

#' Typical magnitudes of the packed block parameters
#'
#' A factor's logarithmic diagonal has no unit. An element below the
#' diagonal has the unit of its row: the outcome's standard deviation in the
#' residual factor, the random effect's scale in the random-effects factor.
#' The optimizer steps in these units, so a change of an outcome's units
#' changes no step.
#' @param block The block.
#' @return One positive scale per packed coordinate, in `.mtraj_pack()` order.
#' @noRd
.mtraj_parscale <- function(block) {
  k <- block$n_classes
  of_rows <- function(scale, free) {
    by_row <- matrix(scale, length(scale), length(scale))
    diag(by_row) <- 1
    by_row[free]
  }
  sigma <- if (block$full_sigma) {
    rep(of_rows(block$member_scale, block$sigma_free), if (block$sigma_shared) 1L else k)
  } else rep(1, sum(ifelse(block$sigma_shared, 1L, k)))
  g <- if (block$n_random == 0L) numeric() else
    rep(of_rows(block$random_scale, block$g_free), if (block$g_shared) 1L else k)
  c(sigma, g)
}

#' Refuse a covariance structure the design does not identify
#'
#' Within a class the covariance of a unit's stacked Gaussian outcomes is
#' linear in the residual (co)variances and the random effects'
#' (co)variances: `V_i = sum_p theta_p A_ip`. The parameters are identified
#' by the second moments only when the maps `A_p = (A_ip)_i` are linearly
#' independent over the units' patterns: a residual covariance between two
#' outcomes never observed on the same occasion has `A = 0`; a random
#' intercept of persons observed once has the residual variance's `A`; a
#' covariance between the random effects of processes observed on disjoint
#' persons has `A = 0`. The rank is that of the Gram matrix of the maps,
#' each scaled to unit length.
#' @param block The block.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.mtraj_check_identified <- function(block) {
  n_members <- block$n_members
  # A residual covariance matrix is over the outcomes; without one the
  # residual variances are those of the residual units.
  residual <- if (block$full_sigma) {
    which(lower.tri(diag(n_members), diag = TRUE), arr.ind = TRUE)
  } else cbind(seq_len(block$n_sigma), seq_len(block$n_sigma))
  residual_name <- if (block$full_sigma) block$members else ifelse(
    is.na(block$sigma_occasion), block$members[block$sigma_member],
    sprintf("%s at %s", block$members[block$sigma_member], block$sigma_occasion))
  implied <- tcrossprod(block$g_free * 1) > 0
  random <- which(lower.tri(diag(block$n_random), diag = TRUE) & implied, arr.ind = TRUE)
  labels <- c(
    ifelse(residual[, 1L] == residual[, 2L],
           sprintf("the residual variance of %s", residual_name[residual[, 1L]]),
           sprintf("the residual covariance of %s and %s", residual_name[residual[, 1L]],
                   residual_name[residual[, 2L]])),
    if (nrow(random) > 0L) ifelse(
      random[, 1L] == random[, 2L],
      sprintf("the variance of the random %s", block$random_label[random[, 1L]]),
      sprintf("the covariance of the random %s and %s", block$random_label[random[, 1L]],
              block$random_label[random[, 2L]])))
  symmetric <- function(size, a, b) {
    basis <- matrix(0, size, size)
    basis[a, b] <- 1
    basis[b, a] <- 1
    basis
  }
  maps <- lapply(block$patterns, function(pattern) {
    lower <- lower.tri(pattern$same, diag = TRUE)
    of_residual <- vapply(seq_len(nrow(residual)), function(index) {
      basis <- symmetric(if (block$full_sigma) n_members else block$n_sigma,
                         residual[index, 1L], residual[index, 2L])
      (basis[pattern$sigma, pattern$sigma, drop = FALSE] * pattern$same)[lower]
    }, numeric(sum(lower)))
    of_random <- vapply(seq_len(nrow(random)), function(index) {
      basis <- symmetric(block$n_random, random[index, 1L], random[index, 2L])
      (pattern$z %*% tcrossprod(basis, pattern$z))[lower]
    }, numeric(sum(lower)))
    cbind(matrix(of_residual, sum(lower)), matrix(of_random, sum(lower)))
  })
  gram <- Reduce(`+`, lapply(maps, crossprod))
  length_of <- sqrt(diag(gram))
  absent <- length_of <= 0
  refuse <- function(which_ones, reason) {
    stop(errorCondition(sprintf(paste(
      "The data do not identify %s: %s. Leave the parameter out of the model",
      "(`residual_covariance`, `random`, `random_cross_covariance`)."),
      paste(labels[which_ones], collapse = ", "), reason),
      class = "latents_not_identified", call = NULL))
  }
  if (any(absent)) {
    refuse(absent, "no unit has the observations it relates")
  }
  decomposition <- eigen(gram / tcrossprod(length_of), symmetric = TRUE)
  deficient <- decomposition$values <= 1e-10 * max(decomposition$values)
  if (any(deficient)) {
    involved <- rowSums(abs(decomposition$vectors[, deficient, drop = FALSE]) > 1e-6) > 0
    refuse(involved, paste(
      "they enter every unit's covariance matrix only through one combination",
      "(a random effect needs units with more observations of the outcome than it",
      "has random effects and a residual)"))
  }
  invisible(NULL)
}

#' Log densities of the block, and their derivatives
#'
#' For a pattern of `n` stacked rows with residuals `r` and covariance
#' `V = Z G Z' + R`, the log density is `-(n log(2 pi) + log|V| + r' V^-1 r) /
#' 2`. With `q = V^-1 r`, its derivative in the linear predictor is `q`, and
#' in a covariance parameter `tr(S dV)` with `S = (q q' - V^-1) / 2`
#' (Lindstrom and Bates, 1988). For `G = L L'` that is `2 (S_G L)` in the
#' free elements of `L`, `S_G = Z' S Z`; the residual covariance matrix has
#' the same form over the pairs of rows of one occasion.
#'
#' @param block The block.
#' @param values The unpacked covariance parameters (`.mtraj_unpack()`).
#' @param residual Stacked residuals, rows by classes.
#' @param derivatives Whether to compute the derivatives too.
#' @return A list with `log_density` (units by classes; zero for a unit
#'   without Gaussian rows) and, with `derivatives`, `eta` (stacked rows by
#'   classes) and `sigma` and `g`: per class, units by the class's packed
#'   covariance coordinates.
#' @references Lindstrom, M. J., & Bates, D. M. (1988). Newton-Raphson and EM
#'   algorithms for linear mixed-effects models for repeated-measures data.
#'   Journal of the American Statistical Association, 83, 1014-1022.
#' @noRd
.mtraj_evaluate <- function(block, values, residual, derivatives = FALSE) {
  k <- block$n_classes
  n_members <- block$n_members
  sigma_at <- which(block$sigma_free, arr.ind = TRUE)
  g_at <- which(block$g_free, arr.ind = TRUE)
  n_sigma <- if (block$full_sigma) nrow(sigma_at) else block$n_sigma
  per_class <- lapply(seq_len(k), function(class) {
    sigma <- values$sigma[[class]]
    g <- values$g[[class]]
    pieces <- lapply(block$patterns, function(pattern) {
      n <- length(pattern$member)
      covariance <- sigma[pattern$sigma, pattern$sigma, drop = FALSE] * pattern$same
      if (block$n_random > 0L) {
        covariance <- covariance + pattern$z %*% tcrossprod(g, pattern$z)
      }
      # A covariance matrix that is not positive definite in floating point
      # (a factor on its floor, an outcome in extreme units) has no density:
      # the point is worth minus infinity, which sets the start aside.
      factor <- tryCatch(chol(covariance), error = function(condition) NULL)
      if (is.null(factor) || any(!is.finite(factor))) {
        size <- nrow(pattern$rows)
        return(list(log_density = rep(-Inf, size), q = matrix(0, size, n),
                    sigma = matrix(0, size, n_sigma), g = matrix(0, size, nrow(g_at))))
      }
      inverse <- chol2inv(factor)
      r <- matrix(residual[pattern$rows, class], nrow(pattern$rows), n)
      q <- r %*% inverse
      log_density <- -0.5 * (n * log(2 * pi) + 2 * sum(log(diag(factor))) +
                               rowSums(q * r))
      if (!derivatives) return(list(log_density = log_density))
      # S over the pairs of rows of one occasion, by the outcomes of the pair.
      # (Residual units: the outcomes, or with occasion variances the
      # occasions of an outcome.)
      pair_sum <- function(a, b) {
        mask <- pattern$same & outer(pattern$sigma == a, pattern$sigma == b)
        0.5 * (rowSums((q %*% mask) * q) - sum(inverse * mask))
      }
      sigma_score <- if (block$full_sigma) {
        s <- array(0, c(nrow(q), n_members, n_members))
        filled <- expand.grid(a = seq_len(n_members), b = seq_len(n_members))
        s[] <- unlist(Map(pair_sum, filled$a, filled$b))
        lower <- values$sigma_factor[[class]]
        vapply(seq_len(nrow(sigma_at)), function(index) {
          a <- sigma_at[index, 1L]
          b <- sigma_at[index, 2L]
          direction <- 2 * drop(matrix(s[, a, ], nrow(q)) %*% lower[, b])
          if (a == b) direction * lower[a, a] else direction
        }, numeric(nrow(q)))
      } else {
        vapply(seq_len(n_sigma), function(b) 2 * sigma[b, b] * pair_sum(b, b),
               numeric(nrow(q)))
      }
      g_score <- if (block$n_random == 0L) matrix(0, nrow(q), 0L) else {
        lower <- values$g_factor[[class]]
        projected <- q %*% pattern$z
        projected_lower <- projected %*% lower
        curvature_lower <- crossprod(pattern$z, inverse %*% pattern$z) %*% lower
        vapply(seq_len(nrow(g_at)), function(index) {
          a <- g_at[index, 1L]
          b <- g_at[index, 2L]
          direction <- projected[, a] * projected_lower[, b] - curvature_lower[a, b]
          if (a == b) direction * lower[a, a] else direction
        }, numeric(nrow(q)))
      }
      list(log_density = log_density, q = q,
           sigma = matrix(sigma_score, nrow(q)), g = matrix(g_score, nrow(q)))
    })
    log_density <- numeric(block$n_units)
    units <- unlist(lapply(block$patterns, `[[`, "units"), use.names = FALSE)
    log_density[units] <- unlist(lapply(pieces, `[[`, "log_density"), use.names = FALSE)
    if (!derivatives) return(list(log_density = log_density))
    eta <- numeric(nrow(block$stacked))
    eta[unlist(lapply(block$patterns, function(pattern) as.vector(pattern$rows)),
               use.names = FALSE)] <-
      unlist(lapply(pieces, function(piece) as.vector(piece$q)), use.names = FALSE)
    scatter <- function(name, width) {
      out <- matrix(0, block$n_units, width)
      out[units, ] <- do.call(rbind, lapply(pieces, `[[`, name))
      out
    }
    list(log_density = log_density, eta = eta, sigma = scatter("sigma", n_sigma),
         g = scatter("g", nrow(g_at)))
  })
  out <- list(log_density = vapply(per_class, `[[`, numeric(block$n_units), "log_density"))
  out$log_density <- matrix(out$log_density, block$n_units, k)
  if (!derivatives) return(out)
  out$eta <- matrix(vapply(per_class, `[[`, numeric(nrow(block$stacked)), "eta"),
                    nrow(block$stacked), k)
  out$sigma <- lapply(per_class, `[[`, "sigma")
  out$g <- lapply(per_class, `[[`, "g")
  out
}

#' Unit scores of the block's covariance parameters
#'
#' By Fisher's identity a unit's score is its posterior-weighted
#' complete-data score: a class's own coordinates carry that class's
#' posterior, and coordinates the classes share the sum over the classes.
#' @param block The block.
#' @param evaluation `.mtraj_evaluate(derivatives = TRUE)`.
#' @param tau Unit posteriors, units by classes.
#' @return Units by packed block coordinates, in `.mtraj_pack()` order.
#' @noRd
.mtraj_scores <- function(block, evaluation, tau) {
  k <- block$n_classes
  weighted <- function(pieces, columns, shared) {
    parts <- lapply(seq_len(k), function(class) {
      pieces[[class]][, columns, drop = FALSE] * tau[, class]
    })
    if (shared) Reduce(`+`, parts) else do.call(cbind, parts)
  }
  sigma <- if (block$full_sigma) {
    weighted(evaluation$sigma, seq_len(ncol(evaluation$sigma[[1L]])), block$sigma_shared)
  } else do.call(cbind, lapply(seq_len(block$n_sigma), function(b) {
    weighted(evaluation$sigma, b, block$sigma_shared[[b]])
  }))
  g <- weighted(evaluation$g, seq_len(ncol(evaluation$g[[1L]])), block$g_shared)
  cbind(sigma, g)
}

#' Starting covariance parameters of the block
#'
#' From a fit without random effects: each outcome's residual variance is
#' split in half between the residual and its random effects, a random
#' effect's share divided by the mean square of its design column; the
#' covariances start at zero.
#' @param block The block.
#' @param variances Members by classes residual variances of the fit without
#'   random effects.
#' @return A list of `sigma` and `g`, one matrix per class.
#' @noRd
.mtraj_start <- function(block, variances) {
  k <- block$n_classes
  has_random <- tabulate(block$random_member, block$n_members) > 0L
  pooled <- rowMeans(variances)
  # Every residual unit of an outcome (its occasions) starts at the
  # outcome's residual variance.
  if (!block$full_sigma) {
    variances <- variances[block$sigma_member, , drop = FALSE]
    has_random <- has_random[block$sigma_member]
    variances[block$sigma_shared, ] <- rowMeans(variances[block$sigma_shared, , drop = FALSE])
  } else if (block$sigma_shared) variances[] <- rowMeans(variances)
  column_square <- exp(2 * (block$sigma_floor[block$random_member] - block$g_floor))
  shares <- 0.5 * pooled[block$random_member] / column_square
  list(sigma = lapply(seq_len(k), function(class) {
         diag(variances[, class] * ifelse(has_random, 0.5, 1), nrow(variances))
       }),
       g = lapply(seq_len(k), function(class) diag(shares, block$n_random)))
}

#' The reported covariance quantities of the block
#'
#' Residual standard deviations, covariances and correlations, and the
#' random effects' variances, covariances and correlations, as functions of
#' the packed block coordinates (for the delta method).
#' @param block The block.
#' @return A list of `table` (one row per quantity: `block`, `class`,
#'   `parameter`, `outcome`, `term`, `with_outcome`, `with_term`, `occasion`:
#'   the occasion of an occasion-specific residual variance) and `value`,
#'   the function from the packed block vector to the quantities.
#' @noRd
.mtraj_natural <- function(block) {
  classes <- paste0("class_", seq_len(block$n_classes))
  pair_rows <- function(size, diagonal_name) {
    at <- which(lower.tri(diag(size), diag = TRUE), arr.ind = TRUE)
    at <- matrix(at, ncol = 2L)
    rbind(data.frame(parameter = ifelse(at[, 1L] == at[, 2L], diagonal_name, "covariance"),
                     row = at[, 1L], column = at[, 2L]),
          data.frame(parameter = rep("correlation", sum(at[, 1L] != at[, 2L])),
                     row = at[at[, 1L] != at[, 2L], 1L],
                     column = at[at[, 1L] != at[, 2L], 2L]))
  }
  residual_rows <- if (block$full_sigma) pair_rows(block$n_members, "sd")
  random_rows <- if (block$n_random == 0L) NULL else {
    rows <- pair_rows(block$n_random, "variance")
    # A covariance the model sets to zero is not a quantity of the fit.
    covariance <- tcrossprod(block$g_free * 1)
    rows[rows$row == rows$column | covariance[cbind(rows$row, rows$column)] > 0, ,
         drop = FALSE]
  }
  frame <- function(rows, kind, shared) {
    if (is.null(rows)) return(NULL)
    labels <- if (all(shared)) "all" else classes
    out <- do.call(rbind, lapply(seq_along(labels), function(index) {
      cbind(data.frame(block = kind, class = labels[[index]], class_index = index), rows)
    }))
    out
  }
  # Without a residual covariance each outcome shares its standard deviation
  # between the classes or not, on its own: one row, or one per class.
  residual <- if (block$full_sigma) {
    frame(residual_rows, "residual", block$sigma_shared)
  } else do.call(rbind, lapply(seq_len(block$n_sigma), function(b) {
    frame(data.frame(parameter = "sd", row = b, column = b), "residual",
          block$sigma_shared[[b]])
  }))
  # The outcome of a residual row: of its residual unit.
  residual_member <- if (block$full_sigma) seq_len(block$n_members) else block$sigma_member
  random <- frame(random_rows, "random", block$g_shared)
  table <- rbind(residual, random)
  is_residual <- table$block == "residual"
  table$outcome <- ifelse(is_residual, block$members[residual_member[table$row]],
                          block$members[block$random_member][table$row])
  table$term <- ifelse(is_residual, NA_character_, block$random_term[table$row])
  table$with_outcome <- ifelse(is_residual, block$members[residual_member[table$column]],
                               block$members[block$random_member][table$column])
  table$occasion <- if (block$full_sigma) NA_character_ else
    ifelse(is_residual, block$sigma_occasion[table$row], NA_character_)
  table$with_term <- ifelse(is_residual, NA_character_, block$random_term[table$column])
  value <- function(theta) {
    values <- .mtraj_unpack(block, theta)
    vapply(seq_len(nrow(table)), function(index) {
      matrix <- if (is_residual[[index]]) values$sigma[[table$class_index[[index]]]] else
        values$g[[table$class_index[[index]]]]
      a <- table$row[[index]]
      b <- table$column[[index]]
      switch(table$parameter[[index]],
             sd = sqrt(matrix[a, a]),
             variance = matrix[a, a],
             covariance = matrix[a, b],
             correlation = matrix[a, b] / sqrt(matrix[a, a] * matrix[b, b]))
    }, numeric(1))
  }
  list(table = table[c("block", "class", "parameter", "outcome", "term", "with_outcome",
                       "with_term", "occasion")], value = value)
}
