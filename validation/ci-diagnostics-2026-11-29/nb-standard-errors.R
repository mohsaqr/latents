# Why latents' one-class negative-binomial standard errors differ from MASS::glm.nb()'s
# (tests/equivalence/test-negative-binomial-regression.R; 0.053429 against 0.054488).
# Run on ci: R CMD INSTALL . && Rscript validation/ci-diagnostics-2026-11-29/nb-standard-errors.R
# Candidates: glm.nb's vcov (expected information for beta, theta fixed), the expected information
# with theta estimated, the observed information for beta alone, and the full observed information
# (beta and log theta) by numDeriv.
suppressPackageStartupMessages(library(latents))
set.seed(5)
n <- 1000
x <- stats::runif(n, 0, 2)
class <- 1L + (stats::runif(n) < 0.4)
mu <- exp(ifelse(class == 1L, 0.5 + 0.8 * x, 3 - x))
data <- data.frame(y = stats::rnbinom(n, size = 1 / c(0.2, 0.25)[class], mu = mu), x = x)
fit <- mixture_regression(y ~ x, data, n_classes = 1, family = "negative_binomial", n_starts = 1, seed = 1)
reference <- MASS::glm.nb(y ~ x, data = data, control = stats::glm.control(epsilon = 1e-12, maxit = 100))
X <- cbind(1, data$x)
loglik <- function(par) {
  sum(stats::dnbinom(data$y, size = exp(par[3]), mu = exp(drop(X %*% par[1:2])), log = TRUE))
}
estimate <- c(stats::coef(reference), log(reference$theta))
observed_full <- solve(-numDeriv::hessian(loglik, estimate))
observed_beta <- solve(-numDeriv::hessian(function(b) loglik(c(b, estimate[3])), estimate[1:2]))
m <- drop(exp(X %*% estimate[1:2]))
theta <- reference$theta
# Expected information of NB2 with log link: beta block X' W X, W = mu / (1 + mu / theta);
# the beta-theta block is zero in expectation, so estimating theta leaves it unchanged.
expected_beta <- solve(crossprod(X, X * (m / (1 + m / theta))))
latents_se <- unname(sqrt(diag(vcov(fit)))[c("coefficient.class_1.(Intercept)", "coefficient.class_1.x")])
table <- data.frame(
  term = c("(Intercept)", "x"),
  latents = latents_se,
  glm_nb_vcov = unname(sqrt(diag(stats::vcov(reference)))),
  expected_information = sqrt(diag(expected_beta)),
  observed_beta_theta_fixed = sqrt(diag(observed_beta)),
  observed_full_numDeriv = sqrt(diag(observed_full))[1:2])
print(table, digits = 10, row.names = FALSE)
relative <- function(a, b) max(abs(a - b) / abs(b))
cat(sprintf("max relative difference latents vs glm.nb vcov:            %.3e\n", relative(latents_se, table$glm_nb_vcov)))
cat(sprintf("max relative difference latents vs expected information:   %.3e\n", relative(latents_se, table$expected_information)))
cat(sprintf("max relative difference latents vs observed (theta fixed): %.3e\n", relative(latents_se, table$observed_beta_theta_fixed)))
cat(sprintf("max relative difference latents vs observed full numDeriv: %.3e\n", relative(latents_se, table$observed_full_numDeriv)))
cat(sprintf("glm.nb vcov vs expected information written here:          %.3e\n", relative(table$glm_nb_vcov, table$expected_information)))
cat(sprintf("latents log-lik %.10f, glm.nb %.10f\n", as.numeric(logLik(fit)), as.numeric(stats::logLik(reference))))
print(sessionInfo()$platform)
