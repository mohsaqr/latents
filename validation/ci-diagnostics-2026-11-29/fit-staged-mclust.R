# tests/equivalence/test-accessors-misc.R:327: the first stage of fit_staged() against mclust.
# On ci (arm64) one variance differed by 1.3e-6 relative; on GitHub (x86_64) all agree within 1e-6.
# Where do the two points sit, how flat is the likelihood there, and how far does mclust's EM still
# move? Run on ci: R CMD INSTALL . && Rscript validation/ci-diagnostics-2026-11-29/fit-staged-mclust.R
suppressPackageStartupMessages(library(latents))
staged_vars <- c("happy", "exhausted")
x <- as.matrix(student_esm[staged_vars])
staged <- fit_staged(student_esm, staged_vars, "student", n_profiles = 2, n_group_classes = 2,
                     n_starts = 3, seed = 1, tol = 1e-12, max_iter = 100000L)
profiles <- get_results(staged, "profiles")
means <- matrix(profiles$mean, 2L, 2L)
variances <- matrix(profiles$variance, 2L, 2L)
log_density <- vapply(1:2, \(k) stats::dnorm(x[, 1L], means[1L, k], sqrt(variances[1L, k]), log = TRUE) +
                        stats::dnorm(x[, 2L], means[2L, k], sqrt(variances[2L, k]), log = TRUE), numeric(nrow(x)))
z <- exp(log_density - apply(log_density, 1L, max))
z <- z / rowSums(z)
run <- function(iterations) mclust::meVVI(data = x, z = z,
  control = mclust::emControl(tol = c(0, 0), itmax = c(iterations, iterations)))
points <- lapply(c(20000, 100000, 400000), run)
measurement_ll <- subset(get_results(staged, "stages"), stage == "measurement")$log_likelihood
cat(sprintf("latents first-stage log likelihood %.12f\n", measurement_ll))
latents_vec <- c(as.vector(means), as.vector(variances))
invisible(lapply(seq_along(points), function(i) {
  p <- points[[i]]
  vec <- c(as.vector(p$parameters$mean), as.vector(apply(p$parameters$variance$sigma, 3L, diag)))
  cat(sprintf("mclust %6d iterations: loglik %.12f (latents - mclust %.3e); max rel parameter diff %.3e; per parameter %s\n",
              c(20000, 100000, 400000)[i], p$loglik, measurement_ll - p$loglik,
              max(abs(latents_vec - vec) / abs(vec)),
              paste(sprintf("%.2e", (latents_vec - vec) / vec), collapse = " ")))
}))
# Curvature of the first-stage likelihood at latents' point: means, log variances, logit share.
shares <- colMeans(z)
ll <- function(par) {
  m <- matrix(par[1:4], 2L, 2L); v <- matrix(exp(par[5:8]), 2L, 2L)
  p <- stats::plogis(par[9]); w <- c(p, 1 - p)
  dens <- vapply(1:2, \(k) w[k] * stats::dnorm(x[, 1L], m[1L, k], sqrt(v[1L, k])) *
                   stats::dnorm(x[, 2L], m[2L, k], sqrt(v[2L, k])), numeric(nrow(x)))
  sum(log(rowSums(dens)))
}
par <- c(as.vector(means), log(as.vector(variances)), stats::qlogis(points[[3]]$parameters$pro[1]))
hessian <- -numDeriv::hessian(ll, par)
eig <- eigen(hessian, symmetric = TRUE)
cat(sprintf("observed information eigenvalues: %s\n", paste(sprintf("%.3e", eig$values), collapse = " ")))
se <- sqrt(diag(solve(hessian)))
cat(sprintf("standard errors (means, log variances, logit share): %s\n", paste(sprintf("%.3e", se), collapse = " ")))
cat(sprintf("a log-likelihood gap of 2.2e-10 moves a parameter along the flattest direction by up to %.3e\n",
            sqrt(2 * 2.2e-10 / min(eig$values))))
cat(sprintf("rounding of the log likelihood (n * eps * |LL|): %.3e\n", nrow(x) * .Machine$double.eps * abs(measurement_ll)))
print(sessionInfo()$platform); print(extSoftVersion()[["BLAS"]])
