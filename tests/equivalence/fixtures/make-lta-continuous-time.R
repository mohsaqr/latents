# Writes the stored references of test-lta-continuous-time.R:
#
#   fixtures/lta-continuous-time-msm.json   msm fits of the continuous-time
#       hidden Markov models of tests/equivalence/data/continuous-time-lta-
#       {gaussian,mixed}.dat, run here. msm maximises by BFGS on numerical
#       gradients; each model is fitted, then refitted from its own
#       estimates, with reltol = 1e-14.
#   fixtures/lta-continuous-time-latentgold.json   Latent GOLD 6.1 syntax
#       (`timeinterval`, transition coding) on the same data, read from the
#       listings of the kit equivalence/continuous-time-lta/ (its README.md
#       and run-latentgold.sh). Tables `fit` (case, log likelihood, free
#       parameters) and `transition` (case, term, from, to, estimate, se):
#       the log intensities (`term` "1") and the covariate's effects on them;
#       and `means` (case, state, the state's mean of y1, which names it).
#       The listing prints four decimals.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-lta-continuous-time.R

library(msm)
data_path <- function(name) {
  file.path("tests", "equivalence", "data", sprintf("continuous-time-lta-%s.dat", name))
}
control <- list(reltol = 1e-14, maxit = 20000)
refit <- function(fit_from) {
  first <- fit_from(NULL)
  fit_from(first)
}
log_rates <- function(fit) {
  rates <- fit$estimates[names(fit$estimates) == "qbase"]
  errors <- sqrt(diag(fit$covmat))[names(fit$estimates) == "qbase"]
  list(estimate = unname(rates), standard_error = unname(errors))
}
decoded <- function(fit) {
  path <- viterbi.msm(fit)
  list(fitted = as.integer(path$fitted), posterior = unname(as.matrix(path$pstate)))
}

# --- gaussian: two states, two Gaussian indicators -------------------------
gaussian <- utils::read.table(data_path("gaussian"), header = TRUE)
fit_gaussian <- function(previous) {
  rates <- if (is.null(previous)) rbind(c(0, 0.3), c(0.3, 0)) else {
    q <- previous$Qmatrices$baseline
    diag(q) <- 0
    q
  }
  msm(cbind(y1, y2) ~ time, subject = id, data = gaussian, qmatrix = rates,
      hmodel = list(hmmMV(hmmNorm(0, 1), hmmNorm(1, 1)),
                    hmmMV(hmmNorm(2, 1), hmmNorm(-1, 1))),
      est.initprobs = TRUE, initprobs = c(0.5, 0.5), method = "BFGS",
      control = control)
}
g <- refit(fit_gaussian)
g_sojourn <- sojourn.msm(g)
g_outcome <- g$hmodel
gaussian_result <- list(
  log_likelihood = -g$minus2loglik / 2, n_parameters = g$paramdata$npars -
    sum(names(g$estimates) == "initpbase"),
  intensity = unname(g$Qmatrices$baseline),
  intensity_se = unname(g$QmatricesSE$baseline),
  log_intensity = log_rates(g),
  transition_1 = unname(unclass(pmatrix.msm(g, t = 1))),
  transition_2_5 = unname(unclass(pmatrix.msm(g, t = 2.5))),
  sojourn = list(estimate = g_sojourn$estimates, standard_error = g_sojourn$SE),
  initial = unname(g$hmodel$initprobs[, "Estimate"]),
  estimates = unname(g$estimates), estimate_names = names(g$estimates),
  standard_errors = unname(sqrt(diag(g$covmat))),
  natural = unname(g$paramdata$estimates.t),
  decoding = decoded(g))

# --- mixed: three states, Gaussian + two categorical, a covariate, NAs ------
# msm 1.8.2 returns a different likelihood when hmmMV() holds two hmmCat()
# outcomes with different numbers of categories (at fixed parameters:
# -8023.888 against -7833.236 for the binomial form of the same model, which
# equals the value of each outcome fitted alone and latents' value). The
# binary indicator u2 is therefore given to msm as hmmBinom(size = 1).
mixed <- utils::read.table(data_path("mixed"), header = TRUE)
mixed$b2 <- mixed$u2 - 1L
fit_mixed <- function(previous) {
  rates <- rbind(c(0, 0.3, 0.2), c(0.2, 0, 0.25), c(0.1, 0.3, 0))
  slopes <- NULL
  if (!is.null(previous)) {
    rates <- qmatrix.msm(previous, covariates = list(g = 0), ci = "none")
    rates <- unclass(rates)
    diag(rates) <- 0
    slopes <- list(g = unname(previous$estimates[names(previous$estimates) == "qcov"]))
  }
  msm(cbind(y1, u1, b2) ~ time, subject = id, data = mixed, qmatrix = rates,
      hmodel = list(
        hmmMV(hmmNorm(-2, 1), hmmCat(c(.8, .1, .1)), hmmBinom(1, .1)),
        hmmMV(hmmNorm(0, 1), hmmCat(c(.1, .8, .1)), hmmBinom(1, .5)),
        hmmMV(hmmNorm(2, 1), hmmCat(c(.1, .1, .8)), hmmBinom(1, .9))),
      covariates = ~ g, covinits = slopes, center = FALSE,
      est.initprobs = TRUE, initprobs = c(0.5, 0.3, 0.2), method = "BFGS",
      control = control)
}
m <- refit(fit_mixed)
slope_index <- names(m$estimates) == "qcov"
mean_g <- 0.5
at <- function(value) unname(unclass(qmatrix.msm(m, covariates = list(g = value), ci = "none")))
mixed_result <- list(
  log_likelihood = -m$minus2loglik / 2,
  intensity_g0 = at(0), intensity_g1 = at(1),
  slope = list(estimate = unname(m$estimates[slope_index]),
               standard_error = unname(sqrt(diag(m$covmat))[slope_index])),
  initial = unname(m$hmodel$initprobs[, "Estimate"]),
  estimates = unname(m$estimates), estimate_names = names(m$estimates),
  standard_errors = unname(sqrt(diag(m$covmat))),
  natural = unname(m$paramdata$estimates.t),
  natural_names = names(m$paramdata$estimates.t),
  decoding = decoded(m))

sha <- function(name) unname(tools::sha256sum(data_path(name)))
fixture <- list(
  provenance = list(
    program = "msm", version = as.character(utils::packageVersion("msm")),
    generated_by = "tests/equivalence/fixtures/make-lta-continuous-time.R",
    generated_at = format(Sys.Date()),
    data = list(list(path = data_path("gaussian"), sha256 = sha("gaussian")),
                list(path = data_path("mixed"), sha256 = sha("mixed")))),
  gaussian = gaussian_result, mixed = mixed_result)
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "lta-continuous-time-msm.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE)

# --- Latent GOLD -----------------------------------------------------------
kit <- file.path("equivalence", "continuous-time-lta", "latentgold", "returned")
stopifnot("equivalence/continuous-time-lta is restored and run" =
            file.exists(file.path(kit, "mixed.lst")))
listing <- function(case) {
  iconv(readLines(file.path(kit, paste0(case, ".lst")), warn = FALSE),
        from = "latin1", to = "UTF-8", sub = "")
}
latentgold_fit <- do.call(rbind, lapply(c("gaussian", "mixed"), function(case) {
  lines <- listing(case)
  value <- function(pattern) {
    as.numeric(strsplit(grep(pattern, lines, value = TRUE)[[1L]], "\t")[[1L]][[2L]])
  }
  data.frame(case = case, log_likelihood = value("^Log-likelihood \\(LL\\)"),
             n_parameters = value("^Number of parameters"))
}))
latentgold_transition <- do.call(rbind, lapply(c("gaussian", "mixed"), function(case) {
  fields <- strsplit(grep("^State\\([0-9]\\)\t<-", listing(case), value = TRUE), "\t")
  rows <- do.call(rbind, lapply(fields, function(field) {
    data.frame(case = case, term = trimws(field[[3L]]),
               from = as.integer(gsub("[^0-9]", "", sub("^State\\[-1\\]", "", field[[5L]]))),
               to = as.integer(gsub("[^0-9]", "", field[[1L]])),
               estimate = as.numeric(field[[6L]]), se = field[[7L]])
  }))
  # A reference term (staying) is printed as 0 with "." for its error.
  rows <- rows[rows$from != rows$to, ]
  rows$se <- as.numeric(rows$se)
  row.names(rows) <- NULL
  rows
}))
# The states are told apart by their mean of y1.
latentgold_means <- do.call(rbind, lapply(c("gaussian", "mixed"), function(case) {
  fields <- strsplit(grep("^y1\\t<-\\t1\\t[|]\\tState[(]", listing(case), value = TRUE), "\\t")
  data.frame(case = case,
             state = as.integer(gsub("[^0-9]", "", vapply(fields, `[[`, "", 5L))),
             y1 = as.numeric(vapply(fields, `[[`, "", 6L)))
}))
stopifnot("every off-diagonal term was read with its standard error" =
            nrow(latentgold_transition) == 2L + 12L && !anyNA(latentgold_transition$se))
jsonlite::write_json(list(
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-lta-continuous-time.R",
    generated_at = format(Sys.Date()),
    data = list(list(path = data_path("gaussian"), sha256 = sha("gaussian")),
                list(path = data_path("mixed"), sha256 = sha("mixed"))),
    source = paste("equivalence/continuous-time-lta/latentgold/returned/*.lst: Latent GOLD",
                   "6.1 syntax, `timeinterval dtime`, 50 start sets, tolerance 1e-12")),
  fit = latentgold_fit, transition = latentgold_transition, means = latentgold_means),
  file.path("tests", "equivalence", "fixtures", "lta-continuous-time-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE)
