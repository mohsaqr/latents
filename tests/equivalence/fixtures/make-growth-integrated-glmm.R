# Writes fixtures/growth-integrated-glmm.json, the one-class references of
# test-growth-integrated.R, copied from three JStats fixtures (read only; the
# JStats repository at branch latents-sync, commit f45cb6099):
#
#   vector    tests/fixtures/glmm-agq-vector-ref.json: a logistic and a Poisson
#             GLMM with a correlated random intercept and slope, (1 + x | g),
#             whose maximum likelihood estimate is computed from the EXACT
#             marginal likelihood (nested stats::integrate, rel.tol 1e-11) by
#             stats::optim; with lme4::glmer's Laplace fit of the same data
#             (generator validation/r-reference/glmm-agq-vector-ref.R, R 4.5.2,
#             lme4 1.1.38)
#   ordinal   tests/fixtures/growth-ordinal-glmm-ref.json, scenario 1:
#             ordinal::clmm(y ~ time * x + (time | id)), the Laplace
#             approximation, 100 persons at four occasions
#
# The data are embedded in the fixture.
#
# Run from the package root, with the path of the JStats checkout:
#   Rscript tests/equivalence/fixtures/make-growth-integrated-glmm.R ~/Github/JStats

arguments <- commandArgs(trailingOnly = TRUE)
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "give the path of the JStats checkout" = length(arguments) == 1L)
jstats <- arguments[[1L]]
commit <- system2("git", c("-C", jstats, "rev-parse", "--short", "HEAD"), stdout = TRUE)
stopifnot("JStats is at commit f45cb6099" = identical(commit, "f45cb6099"))
read_jstats <- function(file) {
  jsonlite::fromJSON(file.path(jstats, "tests", "fixtures", file), simplifyVector = TRUE)
}

vector <- read_jstats("glmm-agq-vector-ref.json")
cases <- vector$cases
vector_cases <- lapply(seq_len(nrow(cases)), \(i) {
  list(id = cases$id[[i]], family = cases$family[[i]],
       data = data.frame(y = cases$y[[i]], x = cases$x[[i]], x2 = cases$x2[[i]],
                         g = cases$g[[i]]),
       exact = list(log_likelihood = cases$logLik_raw[[i]], fixef = cases$fixef[[i]],
                    var_intercept = cases$var_intercept[[i]],
                    var_slope = cases$var_slope[[i]], corr = cases$corr[[i]]),
       laplace = list(log_likelihood = cases$laplace_logLik[[i]],
                      fixef = cases$laplace_fixef[[i]]))
})

ordinal <- read_jstats("growth-ordinal-glmm-ref.json")$scenario1
responses <- ordinal$data
n_persons <- nrow(responses)
times <- ordinal$timeScores
ordinal_data <- data.frame(id = rep(seq_len(n_persons), each = length(times)),
                           time = rep(times, n_persons),
                           x = rep(ordinal$x[seq_len(n_persons)], each = length(times)),
                           y = as.vector(t(responses)))
stopifnot("one x per person" = length(ordinal$x) %in% c(n_persons, n_persons * length(times)))
if (length(ordinal$x) == n_persons * length(times)) ordinal_data$x <- ordinal$x
expected <- ordinal$expected

content <- list(
  vector = vector_cases,
  ordinal = list(data = ordinal_data, r_code = "ordinal::clmm(y ~ time * x + (time | id))",
                 log_likelihood = expected$logLik, n_parameters = expected$npar,
                 thresholds = expected$thresholds, threshold_names = expected$thresholdNames,
                 beta = expected$beta, beta_names = expected$betaNames,
                 beta_se = expected$betaSE, var_intercept = expected$var_intercept,
                 var_slope = expected$var_slope, cov = expected$cov_is),
  provenance = list(
    program = "R (stats::integrate exact likelihood, lme4::glmer, ordinal::clmm)",
    version = "R 4.5.2, lme4 1.1.38",
    generated_by = "tests/equivalence/fixtures/make-growth-integrated-glmm.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(embedded = "vector, ordinal"),
    source = sprintf(paste("JStats (branch latents-sync, commit %s), read only:",
                           "tests/fixtures/glmm-agq-vector-ref.json (generator",
                           "validation/r-reference/glmm-agq-vector-ref.R) and",
                           "tests/fixtures/growth-ordinal-glmm-ref.json scenario1"), commit)))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-integrated-glmm.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
