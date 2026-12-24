# Mixtures of factor analysers: the unique-variance structures of the
# parsimonious Gaussian mixture family beyond the four diagonal ones.
#
# Within profile k the covariance is Lambda_k Lambda_k' + Psi_k
# (R/factor-mixture.R). McNicholas and Murphy (2008) constrain Psi_k to be
# equal across profiles or not, and isotropic (psi I) or not: eight
# structures, named by three letters (loadings, Psi, isotropy; C constrained,
# U not). McNicholas and Murphy (2010) write Psi_k = omega_k Delta_k with
# |Delta_k| = 1 and constrain the two parts separately, which adds four:
# omega_k Delta (CCUU, UCUU) and omega Delta_k (CUCU, UUCU), named by four
# letters (loadings, Delta, omega, and U for a Delta that is not the
# identity). `fmm(variance_model = )` names the unique-variance part:
#
#   "equal"              Psi            CCU, UCU     d parameters
#   "varying"            Psi_k          CUU, UUU     k d
#   "isotropic"          psi I          CCC, UCC     1
#   "isotropic_varying"  psi_k I        CUC, UUC     k
#   "proportional"       omega_k Delta  CCUU, UCUU   k + d - 1
#   "equal_volume"       omega Delta_k  CUCU, UUCU   1 + k (d - 1)
#
# The M-step is the conditional maximum of the expected complete-data log
# likelihood in Psi given the loadings, from the residual r_ik =
# [S_k - 2 Lambda_k beta_k S_k + Lambda_k Theta_k Lambda_k']_ii of the
# alternating cycle (McNicholas & Murphy, 2010, section 3).
#
# McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
# models. Statistics and Computing, 18, 285-296.
# McNicholas, P. D., & Murphy, T. B. (2010). Model-based clustering of
# microarray expression data via latent Gaussian mixture models.
# Bioinformatics, 26, 2705-2712.

#' The letters that follow the loadings' in a structure code
#' @return A named character vector: `variance_model` values and their
#'   letters.
#' @noRd
.latents_factor_variance_letters <- function() {
  c(equal = "CU", varying = "UU", isotropic = "CC", isotropic_varying = "UC",
    proportional = "CUU", equal_volume = "UCU")
}

#' The `variance_model` a structure code's letters name
#' @param letters The code without its first letter, such as `"CUU"`.
#' @return A single `variance_model` value.
#' @noRd
.latents_factor_variance_model <- function(letters) {
  known <- .latents_factor_variance_letters()
  stopifnot("the letters must name a unique-variance structure" =
              length(letters) == 1L && letters %in% known)
  names(known)[match(letters, known)]
}

#' Is a unique-variance structure one of the two diagonal ones?
#' @param variance_model A `variance_model` value, or `NULL` (a model of
#'   Clark et al., whose unique variances are diagonal).
#' @return A single logical.
#' @noRd
.latents_factor_diagonal_model <- function(variance_model) {
  is.null(variance_model) || variance_model %in% c("equal", "varying")
}

#' How many free unique-variance parameters a structure has
#' @param variance_model A `variance_model` value.
#' @param k,d Profiles and indicators.
#' @return A single integer (McNicholas & Murphy, 2008, Table 1; 2010,
#'   Table 1).
#' @noRd
.latents_factor_unique_count <- function(variance_model, k, d) {
  as.integer(switch(variance_model,
    equal = d, varying = k * d, isotropic = 1L, isotropic_varying = k,
    proportional = k + d - 1L, equal_volume = 1L + k * (d - 1L)))
}

#' Refuse a unique-variance structure the rest of the model does not take
#'
#' The isotropic, proportional and equal-volume structures are fitted for
#' the mixtures of factor analysers of continuous indicators.
#' @param variance_model The matched `variance_model`.
#' @param conflicts A named logical vector: what else the call asks for.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.latents_factor_check_variance_model <- function(variance_model, conflicts) {
  if (.latents_factor_diagonal_model(variance_model) || !any(conflicts)) {
    return(invisible(NULL))
  }
  stop(errorCondition(sprintf(paste(
    "`variance_model = \"%s\"` is fitted for a mixture of factor analysers of",
    "continuous indicators (`intercepts = \"varying\"`, `factor_variances =",
    "\"equal\"`), not with %s. Use \"equal\" or \"varying\"."),
    variance_model, paste(names(conflicts)[conflicts], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' The unique variances that maximize the M-step given the loadings
#'
#' With `r_ik` the residual of indicator i in profile k and `pi_k` the
#' profiles' shares, the expected complete-data log likelihood is, up to a
#' constant, `-n/2 sum_k pi_k sum_i (log psi_ik + r_ik / psi_ik)`. Its
#' maximum is
#' * isotropic: `psi = sum_k pi_k mean_i(r_ik)`;
#' * isotropic and varying: `psi_k = mean_i(r_ik)`;
#' * equal volume (`omega Delta_k`): `delta_ik = r_ik / g_k` with `g_k` the
#'   geometric mean of profile k's residuals, and `omega = sum_k pi_k g_k`;
#' * proportional (`omega_k Delta`): no closed form; `omega_k = mean_i(r_ik /
#'   delta_i)` and `delta_i` proportional to `sum_k pi_k r_ik / omega_k`,
#'   scaled to a product of one, are each the maximum given the other and
#'   are alternated from the current values.
#'
#' @param residual A d by k matrix of residuals.
#' @param shares The profiles' shares, summing to one.
#' @param variance_model `"isotropic"`, `"isotropic_varying"`,
#'   `"proportional"` or `"equal_volume"`.
#' @param current The current k by d unique variances.
#' @param floor A positive lower bound for the residuals, whose logarithms
#'   are taken.
#' @param sweeps How many alternations the proportional structure takes.
#' @return A k by d matrix of unique variances, each at least `floor`. Where
#'   the values above would leave one below it, the maximum under that bound
#'   and the structure together (`.latents_factor_unique_bounded()`).
#' @noRd
.latents_factor_unique_update <- function(residual, shares, variance_model,
                                          current, floor, sweeps = 20L) {
  d <- nrow(residual)
  k <- ncol(residual)
  given <- residual
  residual <- pmax(residual, floor)
  if (identical(variance_model, "isotropic")) {
    return(matrix(sum(colMeans(residual) * shares), k, d))
  }
  if (identical(variance_model, "isotropic_varying")) {
    return(matrix(colMeans(residual), k, d))
  }
  if (identical(variance_model, "equal_volume")) {
    geometric <- exp(colMeans(log(residual)))
    omega <- sum(shares * geometric)
    found <- t(sweep(residual, 2L, omega / geometric, "*"))
    return(if (all(given >= floor) && all(found >= floor)) found else
      .latents_factor_unique_bounded(given, shares, variance_model, found, floor))
  }
  stopifnot("`variance_model` must be a constrained unique-variance structure" =
              identical(variance_model, "proportional"))
  unit <- function(values) values / exp(mean(log(values)))
  log_current <- log(pmax(current, floor))
  delta <- unit(exp(colSums((log_current - rowMeans(log_current)) * shares)))
  omega <- colMeans(residual / delta)
  # Each sweep starts from the last one's values: a fixed-point iteration,
  # which no apply function expresses. Bounded by `sweeps`.
  for (sweep_index in seq_len(sweeps)) {
    delta <- unit(as.vector(residual %*% (shares / omega)))
    omega <- colMeans(residual / delta)
  }
  found <- outer(omega, delta)
  if (all(given >= floor) && all(found >= floor)) found else
    .latents_factor_unique_bounded(given, shares, variance_model, found, floor)
}

#' Constrained unique variances under their lower bound
#'
#' Raising each unique variance to the bound by itself would leave the
#' structure: profiles of equal volume would have unequal ones. In the
#' coordinates `eta` of `log Psi_k = A_k eta` (`.latents_factor_unique_design()`)
#' the negative of the expected complete-data log likelihood,
#' `sum_k pi_k sum_i (l_ik + r_ik exp(-l_ik))`, is convex and the bound is a
#' set of linear inequalities, so the maximum under both is found by an
#' active-set Newton search: Newton steps with the active inequalities held
#' as equations, cut at the first inequality they would break, which joins
#' the set; one whose multiplier is negative leaves it.
#' @param residual A d by k matrix of residuals.
#' @param shares The profiles' shares.
#' @param variance_model `"equal_volume"` or `"proportional"`.
#' @param start A k by d matrix in the structure, whatever its size.
#' @param floor The lower bound.
#' @param max_steps The most Newton steps.
#' @return A k by d matrix in the structure, every entry at least `floor`.
#' @noRd
.latents_factor_unique_bounded <- function(residual, shares, variance_model, start, floor,
                                           max_steps = 500L) {
  d <- nrow(residual)
  k <- ncol(residual)
  design <- .latents_factor_unique_design(variance_model, k, d)$design
  stacked <- do.call(rbind, design)
  # Logarithms in units of the bound: every entry is to be at least zero.
  size <- pmax(as.vector(residual) / floor, 0)
  weight <- rep(shares, each = d)
  # Every column of a volume moves its profile's entries together, so adding
  # to the volumes brings any point of the structure inside the bound.
  volume <- qr.solve(stacked, rep(1, d * k))
  eta <- qr.solve(stacked, as.vector(t(log(start / floor))))
  lowest <- min(stacked %*% eta)
  if (lowest < 0) eta <- eta - lowest * volume
  objective <- function(l) sum(weight * (l + size * exp(-l)))
  active <- logical(d * k)
  # Each step starts from the last one's point and set. Bounded by `max_steps`.
  for (step in seq_len(max_steps)) {
    l <- drop(stacked %*% eta)
    gradient <- drop(crossprod(stacked, weight * (1 - size * exp(-l))))
    curvature <- crossprod(stacked, weight * (size * exp(-l) + 1e-10) * stacked)
    held <- stacked[active, , drop = FALSE]
    basis <- if (!any(active)) diag(length(eta)) else {
      across <- qr(t(held))
      qr.Q(across, complete = TRUE)[, -seq_len(across$rank), drop = FALSE]
    }
    move <- if (ncol(basis) == 0L) numeric(length(eta)) else
      -drop(basis %*% solve(crossprod(basis, curvature %*% basis), crossprod(basis, gradient)))
    if (-sum(gradient * move) <= 1e-22 * (1 + abs(objective(l)))) {
      if (!any(active)) break
      # Stationary with the set held: the multipliers say whether it is right.
      multiplier <- qr.coef(qr(t(held)), gradient)
      multiplier[is.na(multiplier)] <- 0
      if (min(multiplier) >= -1e-10) break
      active[which(active)[which.min(multiplier)]] <- FALSE
      next
    }
    change <- drop(stacked %*% move)
    limits <- ifelse(!active & change < 0, -pmax(l, 0) / change, Inf)
    # Halved until the convex objective falls by a share of its slope.
    longest <- min(1, limits)
    lengths <- longest * 2^-(0:30)
    slope <- sum(gradient * move)
    falls <- vapply(lengths, function(length) {
      objective(l + length * change) <= objective(l) + 1e-4 * length * slope + 1e-14
    }, logical(1))
    taken <- lengths[which(falls)[1L]]
    if (is.na(taken)) break
    eta <- eta + taken * move
    if (identical(taken, longest) && longest < 1) active[which.min(limits)] <- TRUE
  }
  # Rounding is taken off along the volumes, which keeps the structure.
  l <- drop(stacked %*% eta)
  eta <- eta + max(0, -min(l)) * volume
  matrix(floor * exp(drop(stacked %*% eta)), k, d, byrow = TRUE)
}

# ---------------------------------------------------------------------------
# Inference: the coordinates.
#
# log Psi_k = A_k eta, with eta the free coordinates: the log of a volume
# (psi, psi_k, omega or omega_k) and, for a shape Delta of determinant one,
# the logs of its first d - 1 entries, the last being minus their sum.

#' The linear map from the unique-variance coordinates to log Psi_k
#' @param variance_model A `variance_model` value.
#' @param k,d Profiles and indicators.
#' @return `NULL` for the diagonal structures; otherwise a list with `design`
#'   (one d by w matrix per profile), `owner` (the profile each of the w
#'   coordinates belongs to, 0 when shared) and `term` (the indicator each
#'   names, 0 for a volume).
#' @noRd
.latents_factor_unique_design <- function(variance_model, k, d) {
  if (.latents_factor_diagonal_model(variance_model)) return(NULL)
  profiles <- seq_len(k)
  ones <- matrix(1, d, 1L)
  shape <- rbind(diag(d - 1L), rep(-1, d - 1L))
  column_of <- function(profile, block) {
    # `block` in the columns of profile `profile` of k blocks, zero elsewhere.
    out <- matrix(0, d, k * ncol(block))
    out[, (profile - 1L) * ncol(block) + seq_len(ncol(block))] <- block
    out
  }
  switch(variance_model,
    isotropic = list(design = rep(list(ones), k), owner = 0L, term = 0L),
    isotropic_varying = list(design = lapply(profiles, column_of, block = ones),
                             owner = profiles, term = rep(0L, k)),
    proportional = list(
      design = lapply(profiles, function(profile) cbind(column_of(profile, ones), shape)),
      owner = c(profiles, rep(0L, d - 1L)),
      term = c(rep(0L, k), seq_len(d - 1L))),
    equal_volume = list(
      design = lapply(profiles, function(profile) cbind(ones, column_of(profile, shape))),
      owner = c(0L, rep(profiles, each = d - 1L)),
      term = c(0L, rep(seq_len(d - 1L), times = k))))
}

#' Encode fitted unique variances in their coordinates
#' @param uniquenesses The fitted k by d unique variances.
#' @param design From `.latents_factor_unique_design()`.
#' @param continuous The indicators' names, escaped for a coordinate label.
#' @return A list with `values`, `names` and `scale`.
#' @noRd
.latents_factor_unique_encode <- function(uniquenesses, design, continuous) {
  stacked <- do.call(rbind, design$design)
  # The fitted values lie in the structure, so the least-squares solution
  # reproduces them; that is asserted, not assumed.
  values <- as.vector(qr.solve(stacked, as.vector(t(log(uniquenesses)))))
  stopifnot("the fitted unique variances must lie in their structure" = isTRUE(all.equal(
    as.vector(stacked %*% values), as.vector(t(log(uniquenesses))),
    tolerance = 1e-6, check.attributes = FALSE)))
  list(values = values,
       names = sprintf("log_uniqueness[%s,%s]",
                       ifelse(design$owner == 0L, "shared", as.character(design$owner)),
                       ifelse(design$term == 0L, "volume",
                              continuous[pmax(design$term, 1L)])),
       scale = rep(1, length(values)))
}

#' Map chart coordinates to covariance matrices under a constrained Psi
#' @param phi The chart coordinates.
#' @param chart From `.latents_factor_chart()`, with a `uniqueness_design`.
#' @param derivatives Whether to return the Jacobian as well.
#' @return As `.latents_factor_chart_map()` returns.
#' @noRd
.latents_factor_design_map <- function(phi, chart, derivatives = FALSE) {
  d <- chart$d
  q <- chart$q
  positions <- chart$positions
  design <- chart$uniqueness_design$design
  loading_index <- function(row) (row - 1L) * chart$per_loadings + seq_len(chart$per_loadings)
  unique_index <- chart$offsets[["uniquenesses"]] + seq_len(chart$widths[["uniquenesses"]])
  loadings <- lapply(seq_len(chart$loading_rows), function(row) {
    block <- matrix(0, d, q)
    block[positions] <- phi[loading_index(row)]
    block
  })
  uniquenesses <- lapply(design, function(block) exp(as.vector(block %*% phi[unique_index])))
  sigma <- lapply(seq_len(chart$k), function(profile) {
    tcrossprod(loadings[[chart$loadings_of[profile]]]) + diag(uniquenesses[[profile]], d)
  })
  parts <- list(loadings = loadings[chart$loadings_of], uniquenesses = uniquenesses)
  if (!derivatives) return(list(sigma = sigma, parts = parts))
  jacobian <- lapply(seq_len(chart$k), function(profile) {
    columns <- matrix(0, d * d, chart$width)
    row <- chart$loadings_of[profile]
    block <- loadings[[row]]
    columns[, loading_index(row)] <- vapply(seq_len(nrow(positions)), function(position) {
      change <- matrix(0, d, q)
      change[positions[position, 1L], positions[position, 2L]] <- 1
      half <- change %*% t(block)
      as.vector(half + t(half))
    }, numeric(d * d))
    # d Psi_k / d eta_j = diag(psi_k * A_k[, j]).
    columns[, unique_index] <- vapply(seq_along(unique_index), function(coordinate) {
      as.vector(diag(uniquenesses[[profile]] * design[[profile]][, coordinate], d))
    }, numeric(d * d))
    columns
  })
  list(sigma = sigma, jacobian = jacobian, parts = parts)
}

#' Delta-method standard errors of constrained unique variances
#'
#' `psi_ik = exp(a_ik' eta)`, so its standard error is `psi_ik
#' sqrt(a_ik' V a_ik)` with `V` the covariance of the coordinates.
#' @param x A fitted mixture of factor analysers.
#' @param frame The unique-variance table: profiles in order, the indicators
#'   within each.
#' @param covariance The covariance of the fit's coordinates, or `NULL`.
#' @return One standard error per row of `frame`, `NA` without a covariance.
#' @noRd
.latents_factor_unique_errors <- function(x, frame, covariance) {
  if (is.null(covariance)) return(rep(NA_real_, nrow(frame)))
  vars <- .multilpa_continuous_names(x)
  factor <- .latents_factor_structure(x$covariance_structure)
  design <- .latents_factor_unique_design(factor$variance_model, x$n_profiles,
                                          length(vars))
  key <- .multilpa_parameter_names(data.frame(
    level = "measurement", parameter = "log_uniqueness",
    outcome = ifelse(design$owner == 0L, "shared", paste0("profile_", design$owner)),
    term = ifelse(design$term == 0L, "volume", vars[pmax(design$term, 1L)])))
  stopifnot("the covariance must name every unique-variance coordinate" =
              all(key %in% rownames(covariance)))
  block <- covariance[key, key, drop = FALSE]
  relative <- unlist(lapply(design$design, function(map) {
    .latents_errors_of(rowSums((map %*% block) * map))
  }), use.names = FALSE)
  frame$unique_variance * relative
}
