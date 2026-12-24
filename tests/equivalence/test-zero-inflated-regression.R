# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Zero-inflated count regression mixtures, mixture_regression(family =
# "zero_inflated_poisson" / "zero_inflated_negative_binomial"), with and
# without covariates on the inflation logit (inflation_covariates). References:
# one class is pscl::zeroinfl() (y ~ x | z); a two-class likelihood written
# with dpois() alone; Mplus 9.1.1 on User's Guide examples 7.2 (mixture
# regression) and 8.11 (LCGA), stored in fixtures/zero-inflated-mplus-ug.json
# by fixtures/make-zero-inflated-mplus.R.

zi_rows <- function(seed = 3, n = 1500) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    mu <- exp(0.5 + 0.4 * x)
    structural <- stats::rbinom(n, 1L, stats::plogis(-0.5 + z))
    data.frame(poisson = stats::rpois(n, mu) * (1L - structural),
               negative_binomial = stats::rnbinom(n, size = 4, mu = mu) * (1L - structural),
               x = x, z = z)
  })
}

zi_one_class <- function(family, outcome, data) {
  latents_fit <- mixture_regression(stats::as.formula(sprintf("%s ~ x", outcome)), data, n_classes = 1,
                                    family = family, inflation_covariates = ~ z, tol = 1e-13)
  reference <- pscl::zeroinfl(stats::as.formula(sprintf("%s ~ x | z", outcome)), data = data,
                              dist = if (identical(family, "zero_inflated_poisson")) "poisson" else "negbin",
                              control = pscl::zeroinfl.control(reltol = 1e-15))
  list(latents = latents_fit, pscl = reference)
}

test_that("one zero-inflated Poisson class with an inflation covariate is pscl::zeroinfl", {
  skip_without_reference("pscl")
  fits <- zi_one_class("zero_inflated_poisson", "poisson", zi_rows())
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  # Both maximise the same likelihood to their own stopping rules (latents' EM
  # at tol = 1e-13, pscl's BFGS at reltol = 1e-15): 1e-10 relative, fixed
  # before the first run.
  expect_reference(as.numeric(logLik(fits$latents)), as.numeric(stats::logLik(fits$pscl)),
                   reference = "pscl", covers = covers,
                   quantity = "log likelihood, one class, inflation on z", tolerance = 1e-10,
                   measure = "relative")
  expect_reference(attr(logLik(fits$latents), "df"), attr(stats::logLik(fits$pscl), "df"),
                   reference = "pscl", covers = covers,
                   quantity = "number of parameters, one class, inflation on z", tolerance = 0)
  terms <- c("count (Intercept)", "count x", "zero (Intercept)", "zero z")
  # pscl's coefficients: count part, then zero part (logit of a structural
  # zero), the order of latents' coefficients here. The two optimisers stop
  # where the likelihood is flat to 1e-10: 1e-5 absolute on the coefficients.
  expect_reference(unname(coef(fits$latents)), unname(stats::coef(fits$pscl)), reference = "pscl",
                   covers = c("mixture_regression()", "coef.latents_mixture_regression()"),
                   quantity = "coefficients, one class: count part and inflation logit", tolerance = 1e-5,
                   key = terms)
  # Both are the inverse observed information (pscl: the Hessian of optim).
  expect_reference(unname(sqrt(diag(vcov(fits$latents)))), unname(sqrt(diag(stats::vcov(fits$pscl)))),
                   reference = "pscl", covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = "standard errors, one class: count part and inflation logit", tolerance = 1e-4,
                   measure = "relative", key = terms)
})

test_that("one zero-inflated negative-binomial class with an inflation covariate is pscl::zeroinfl", {
  skip_without_reference("pscl")
  fits <- zi_one_class("zero_inflated_negative_binomial", "negative_binomial", zi_rows())
  expect_reference(as.numeric(logLik(fits$latents)), as.numeric(stats::logLik(fits$pscl)),
                   reference = "pscl", covers = c("mixture_regression()", "logLik.latents_mixture_regression()"),
                   quantity = "log likelihood, one NB2 class, inflation on z", tolerance = 1e-10,
                   measure = "relative")
  estimates <- coef(fits$latents)
  # latents reports log(dispersion); pscl reports theta = 1 / dispersion.
  expect_reference(c(unname(estimates[c("coefficient.class_1.(Intercept)", "coefficient.class_1.x",
                                        "logit_inflation.class_1", "logit_inflation.common.z")]),
                     exp(-estimates[["log_dispersion.class_1"]])),
                   c(unname(stats::coef(fits$pscl)), fits$pscl$theta), reference = "pscl",
                   covers = c("mixture_regression()", "coef.latents_mixture_regression()"),
                   quantity = "coefficients and theta, one NB2 class", tolerance = 1e-4, measure = "relative",
                   key = c("count (Intercept)", "count x", "zero (Intercept)", "zero z", "theta"))
})

test_that("two classes with an inflation covariate have the dense dpois() likelihood", {
  data <- zi_rows()
  fit <- mixture_regression(poisson ~ x, data, n_classes = 2, family = "zero_inflated_poisson",
                            inflation = "equal", inflation_covariates = ~ z, n_starts = 3, seed = 1)
  estimates <- coef(fit)
  inflation <- stats::plogis(estimates[["logit_inflation.all"]] +
                               estimates[["logit_inflation.common.z"]] * data$z)
  share <- stats::plogis(estimates[["membership.class_2.(Intercept)"]])
  density <- vapply(1:2, function(k) {
    mu <- exp(estimates[[sprintf("coefficient.class_%d.(Intercept)", k)]] +
                estimates[[sprintf("coefficient.class_%d.x", k)]] * data$x)
    c(1 - share, share)[[k]] * (inflation * (data$poisson == 0) +
                                  (1 - inflation) * stats::dpois(data$poisson, mu))
  }, numeric(nrow(data)))
  # The same sum of logs computed twice; only the order of the additions differs.
  expect_reference(as.numeric(logLik(fit)), sum(log(rowSums(density))),
                   reference = "independent: zero-inflated Poisson mixture likelihood from stats::dpois() and plogis()",
                   covers = c("mixture_regression()", "logLik.latents_mixture_regression()"),
                   quantity = "log likelihood, two classes, inflation on z", tolerance = 1e-10,
                   measure = "relative")
})

# Mixtures of counts against flexmix (Gruen and Leisch), on the data of the
# Latent GOLD kit cases p01 (two Poisson classes) and z01 (two Poisson
# classes and one structural-zero probability). flexmix's FLXMRziglm is a
# mixture whose first component is a point mass at zero: with three
# components it is latents' two-class zero-inflated Poisson with inflation =
# "equal" (P(zero component) = p, P(class k) = (1 - p) pi_k). flexmix's EM
# is started from the posteriors of latents' estimates and run to a relative
# change of 1e-13, so both stop at the same maximum.
latentgold_case_data <- function(case) {
  utils::read.delim(reference_data(sprintf("data/latentgold-regression-%s.dat", case)), na.strings = ".")
}

# latents' posteriors of flexmix's components at latents' estimates: for
# the zero-inflated mixture, the structural zero first.
count_posteriors <- function(fit, data, zero_inflated) {
  estimates <- coef(fit)
  shares <- exp(c(0, estimates[["membership.class_2.(Intercept)"]]))
  shares <- shares / sum(shares)
  inflation <- if (zero_inflated) stats::plogis(estimates[["logit_inflation.all"]]) else 0
  counts <- vapply(1:2, function(k) {
    mu <- exp(estimates[[sprintf("coefficient.class_%d.(Intercept)", k)]] +
                estimates[[sprintf("coefficient.class_%d.x", k)]] * data$x)
    (1 - inflation) * shares[[k]] * stats::dpois(data$y, mu)
  }, numeric(nrow(data)))
  joint <- if (zero_inflated) cbind(inflation * (data$y == 0), counts) else counts
  joint / rowSums(joint)
}

flexmix_counts <- function(case, zero_inflated) {
  data <- latentgold_case_data(case)[c("y", "x")]
  fit <- mixture_regression(y ~ x, data, n_classes = 2,
                            family = if (zero_inflated) "zero_inflated_poisson" else "poisson",
                            inflation = if (zero_inflated) "equal" else "varying",
                            n_starts = 20, seed = 1, tol = 1e-13, max_iter = 5000)
  model <- if (zero_inflated) flexmix::FLXMRziglm(family = "poisson") else flexmix::FLXMRglm(family = "poisson")
  reference <- flexmix::flexmix(y ~ x, data = data, k = if (zero_inflated) 3L else 2L, model = model,
                                cluster = count_posteriors(fit, data, zero_inflated),
                                control = list(tolerance = 1e-13, iter.max = 20000, minprior = 0))
  list(fit = fit, reference = reference, data = data)
}

test_that("two Poisson classes, and two with a zero-inflated component, are flexmix's mixtures", {
  skip_without_reference("flexmix")
  invisible(lapply(c(FALSE, TRUE), function(zero_inflated) {
    case <- if (zero_inflated) "z01" else "p01"
    fits <- flexmix_counts(case, zero_inflated)
    label <- if (zero_inflated) "two classes with a structural zero (FLXMRziglm), data z01" else
      "two Poisson classes (FLXMRglm), data p01"
    # The same likelihood maximised by two EMs to 1e-13 relative change:
    # 1e-9 relative, fixed before the first run.
    expect_reference(as.numeric(logLik(fits$fit)), as.numeric(flexmix::logLik(fits$reference)),
                     reference = "flexmix", covers = c("mixture_regression()", "logLik.latents_mixture_regression()"),
                     quantity = sprintf("log likelihood, %s", label), tolerance = 1e-9, measure = "relative")
    expect_reference(attr(logLik(fits$fit), "df"), attr(flexmix::logLik(fits$reference), "df"),
                     reference = "flexmix", covers = c("mixture_regression()", "logLik.latents_mixture_regression()"),
                     quantity = sprintf("number of parameters, %s", label), tolerance = 0)
    # flexmix's count components in latents' class order (paired by the
    # intercept), and the component priors: (1 - p) pi_k and p.
    components <- flexmix::parameters(fits$reference)
    count_columns <- if (zero_inflated) 2:3 else 1:2
    counts <- components[, count_columns, drop = FALSE]
    estimates <- coef(fits$fit)
    ours <- vapply(1:2, function(k) c(estimates[[sprintf("coefficient.class_%d.(Intercept)", k)]],
                                      estimates[[sprintf("coefficient.class_%d.x", k)]]), numeric(2))
    order_theirs <- order(counts[1L, ])
    order_ours <- order(ours[1L, ])
    priors <- flexmix::prior(fits$reference)
    shares <- as.data.frame(get_results(fits$fit, "classes"))$prior
    inflation <- if (zero_inflated) stats::plogis(estimates[["logit_inflation.all"]]) else 0
    expected <- c(as.vector(counts[, order_theirs]), priors[count_columns][order_theirs],
                  if (zero_inflated) priors[[1L]])
    actual <- c(as.vector(ours[, order_ours]), (1 - inflation) * shares[order_ours], if (zero_inflated) inflation)
    key <- c(sprintf("class %d %s", rep(1:2, each = 2), c("(Intercept)", "x")),
             sprintf("class %d prior", 1:2), if (zero_inflated) "zero component prior")
    # Two EMs stopped at 1e-13 relative change in the likelihood: 1e-5
    # absolute on the parameters, fixed before the first run.
    expect_reference(actual, expected, reference = "flexmix",
                     covers = c("mixture_regression()", "coef.latents_mixture_regression()",
                                "get_results.latents_mixture_regression()"),
                     quantity = sprintf("count coefficients and component priors, %s", label), tolerance = 1e-5,
                     key = key)
  }))
})

# crimCV's zero-inflated Poisson trajectory model (Nielsen, Rosenthal,
# Sorensen and Hrudey's dmZIP), the engine of crimCV(model = "ZIP"), given
# the design latents fits: a log rate linear in the wave (X = [1, wave]) and
# an inflation logit constant over the waves (Z = 1), both per group. That is
# latents' zero-inflated Poisson with id, class_level = "group" and inflation
# = "varying". crimCV() itself builds X and Z from B-splines of degree >= 1,
# which would give each group its own inflation slope; dmZIP is called with
# the plain design. Data: the Latent GOLD kit case z04 (400 persons, five
# waves).
test_that("ZIP trajectories with an inflation probability per class are crimCV's dmZIP", {
  skip_without_reference("crimCV")
  data <- latentgold_case_data("z04")
  fit <- mixture_regression(y ~ wave, data[c("id", "wave", "y")], n_classes = 2,
                            family = "zero_inflated_poisson", id = "id", class_level = "group",
                            inflation = "varying", n_starts = 20, seed = 1, tol = 1e-13, max_iter = 5000)
  wide <- matrix(data$y[order(data$id, data$wave)], ncol = 5L, byrow = TRUE)
  dmzip <- utils::getFromNamespace("dmZIP", "crimCV")
  # dmZIP prints its progress with cat(); the printed lines are not results.
  # init is its number of random starts: with 20 it ends at a local maximum
  # (-3336.873, one group of 0.45% with a log-rate intercept of 20.8); with
  # 200 it reaches -3313.751929, latents' and Latent GOLD's maximum.
  utils::capture.output(reference <- withr::with_seed(1, dmzip(wide, X = cbind(1, 0:4), Z = matrix(1, 5L, 1L),
                                                                ng = 2L, rcv = FALSE, init = 200L)))
  estimates <- coef(fit)
  ours <- vapply(1:2, function(k) c(estimates[[sprintf("coefficient.class_%d.(Intercept)", k)]],
                                    estimates[[sprintf("coefficient.class_%d.wave", k)]],
                                    estimates[[sprintf("logit_inflation.class_%d", k)]]), numeric(3))
  theirs <- rbind(reference$beta, reference$gamma)
  order_ours <- order(ours[1L, ])
  order_theirs <- order(theirs[1L, ])
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  # dmZIP's Fortran stopping rule is not documented: 1e-8 relative on the
  # likelihood and 1e-4 absolute on the parameters, fixed before the first run.
  expect_reference(as.numeric(logLik(fit)), reference$llike, reference = "crimCV", covers = covers,
                   quantity = "log likelihood, ZIP trajectories, inflation by class", tolerance = 1e-8,
                   measure = "relative")
  shares <- as.data.frame(get_results(fit, "classes"))$prior
  expect_reference(c(as.vector(ours[, order_ours]), shares[order_ours]),
                   c(as.vector(theirs[, order_theirs]), reference$prob[order_theirs]), reference = "crimCV",
                   covers = c("mixture_regression()", "coef.latents_mixture_regression()",
                              "get_results.latents_mixture_regression()"),
                   quantity = "log-rate intercept and slope, inflation logit and share of each class, ZIP trajectories",
                   tolerance = 1e-4,
                   key = c(sprintf("class %d %s", rep(1:2, each = 3), c("(Intercept)", "wave", "inflation logit")),
                           sprintf("class %d share", 1:2)))
})

mplus_zi <- reference_fixture("fixtures/zero-inflated-mplus-ug.json")

# The latents fit of each example, as Mplus's input states the model.
zi_ug_fit <- function(example) {
  path <- reference_data(sprintf("data/zero-inflated-%s.dat", example))
  if (identical(example, "ex7.2")) {
    data <- stats::setNames(utils::read.table(path)[1:3], c("u", "x1", "x2"))
    fit <- mixture_regression(u ~ x1 + x2, data, n_classes = 2, family = "zero_inflated_poisson",
                              common = ~ x1, membership = ~ x1, inflation = "equal",
                              inflation_covariates = ~ x1 + x2, n_starts = 20, seed = 1, tol = 1e-12,
                              vcov_type = "robust")
    return(list(fit = fit, n = nrow(data), pair_on = "coefficient.class_{k}.(Intercept)"))
  }
  wide <- utils::read.table(path)[1:4]
  long <- data.frame(id = rep(seq_len(nrow(wide)), each = 4L), time = rep(0:3, nrow(wide)),
                     u = as.vector(t(as.matrix(wide))))
  fit <- mixture_regression(u ~ time, long, n_classes = 2, family = "zero_inflated_poisson", id = "id",
                            class_level = "group", inflation = "equal", inflation_covariates = ~ time,
                            n_starts = 20, seed = 1, tol = 1e-12, vcov_type = "robust")
  list(fit = fit, n = nrow(wide), pair_on = "coefficient.class_{k}.(Intercept)")
}

# latents' value and MLR error for each Mplus row: latents' class for Mplus's
# class 1 is the one whose count intercept is nearer Mplus's; Mplus's MLR
# has no CR1 factor, so latents' robust errors are scaled by sqrt((n - 1) / n).
zi_ug_rows <- function(example) {
  case <- zi_ug_fit(example)
  rows <- mplus_zi$parameters[mplus_zi$parameters$example == example, , drop = FALSE]
  estimates <- coef(case$fit)
  errors <- sqrt(diag(vcov(case$fit)) * (case$n - 1) / case$n)
  at <- function(k) estimates[[sub("{k}", k, case$pair_on, fixed = TRUE)]]
  printed_first <- rows$estimate[rows$parameter == case$pair_on & rows$mplus_class %in% 1L][[1L]]
  pairing <- if (abs(at(1L) - printed_first) <= abs(at(2L) - printed_first)) 1:2 else 2:1
  name <- vapply(seq_len(nrow(rows)), function(i) {
    if (is.na(rows$mplus_class[[i]])) return(rows$parameter[[i]])
    sub("{k}", pairing[[rows$mplus_class[[i]]]], rows$parameter[[i]], fixed = TRUE)
  }, character(1))
  sign <- ifelse(rows$flip & pairing[[1L]] == 1L, -1, 1)
  key <- sprintf("%s: %s %s %s", example,
                 ifelse(is.na(rows$mplus_class), "categorical", paste("class", rows$mplus_class)),
                 rows$header, rows$name)
  list(fit = case$fit,
       actual = data.frame(key = key, estimate = sign * unname(estimates[name]), se = unname(errors[name])),
       expected = data.frame(key = key, estimate = rows$estimate, se = rows$se))
}

test_that("User's Guide examples 7.2 and 8.11 are Mplus 9.1.1's zero-inflated Poisson mixtures", {
  examples <- c("ex7.2", "ex8.11")
  compared <- lapply(examples, zi_ug_rows)
  fit_rows <- do.call(rbind, lapply(seq_along(examples), function(i) {
    statistics <- as.data.frame(get_results(compared[[i]]$fit, "fit"))
    data.frame(example = examples[[i]], log_likelihood = statistics$log_likelihood,
               n_parameters = statistics$n_parameters, aic = statistics$aic, bic = statistics$bic)
  }))
  published <- mplus_zi$fit
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  expect_reference(fit_rows[c("example", "n_parameters")], published[c("example", "n_parameters")],
                   reference = mplus_zi, covers = covers,
                   quantity = "number of free parameters, User's Guide ex7.2 and ex8.11", tolerance = 0,
                   key = "example")
  # Printed to three decimals: half a unit of the last digit plus 1e-6 of
  # the largest value (6228), the convention of the Mplus kits.
  expect_reference(fit_rows[c("example", "log_likelihood")], published[c("example", "log_likelihood")],
                   reference = mplus_zi, covers = covers,
                   quantity = "log likelihood, User's Guide ex7.2 and ex8.11", tolerance = 0.0005 + 0.0063,
                   key = "example")
  expect_reference(fit_rows[c("example", "bic")], published[c("example", "bic")],
                   reference = mplus_zi, covers = "mixture_regression()",
                   quantity = "BIC, User's Guide ex7.2 and ex8.11", tolerance = 0.0005 + 0.0063, key = "example")
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  # Estimates and errors printed to three decimals; none is larger than 3
  # in absolute value: 0.0005 + 3e-6.
  expect_reference(bind("actual")[c("key", "estimate")], bind("expected")[c("key", "estimate")],
                   reference = mplus_zi, covers = c("mixture_regression()", "coef.latents_mixture_regression()"),
                   quantity = "every free estimate, User's Guide ex7.2 and ex8.11", tolerance = 0.000503,
                   key = "key")
  expect_reference(bind("actual")[c("key", "se")], bind("expected")[c("key", "se")],
                   reference = mplus_zi, covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = "robust (MLR) standard errors, User's Guide ex7.2 and ex8.11", tolerance = 0.000503,
                   key = "key",
                   note = "Mplus's MLR errors carry no n / (n - 1) factor and latents' do (CR1): latents' times sqrt((n - 1) / n).")
})

mplus_families <- reference_fixture("fixtures/regression-families-mplus.json")

# Mplus 9.1.1 (full) on three more data sets of equivalence/mplus-fixtures
# case 18: a zero-inflated negative-binomial mixture regression with a
# dispersion per class and the inflation logit on a covariate (n = 1200),
# zero-inflated Poisson trajectories with an inflation probability per class
# (500 persons, five waves), and zero-inflated negative-binomial trajectories
# with one dispersion and the inflation logit linear in the wave (450
# persons). Rows built by helper-regression-families.R.
test_that("a ZINB regression with an inflation covariate and ZIP and ZINB trajectories are Mplus 9.1.1's", {
  compared <- regression_families_rows(c("zinbcov", "ziptraj", "zinbtraj"), mplus_families)
  side <- regression_families_side
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  counts <- compared$fit[compared$fit$quantity == "parameters", ]
  expect_reference(side(counts, "actual"), side(counts, "expected"), reference = mplus_families,
                   covers = covers, quantity = "number of free parameters, case 18 zero-inflated models",
                   tolerance = 0, key = "key")
  # Printed to three decimals: half a unit of the last digit, the
  # convention of the Mplus kits, fixed before the case was run.
  likelihoods <- compared$fit[compared$fit$quantity != "parameters", ]
  expect_reference(side(likelihoods, "actual"), side(likelihoods, "expected"), reference = mplus_families,
                   covers = covers, quantity = "log likelihood and BIC, case 18 zero-inflated models",
                   tolerance = 0.0005, key = "key")
  # Mplus's NB dispersion is latents' NB2 alpha; its inflation logits
  # (u#1) are latents' logit_inflation.
  expect_reference(side(compared$estimates, "actual"), side(compared$estimates, "expected"),
                   reference = mplus_families,
                   covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                   quantity = "count coefficients, dispersions and inflation logits, case 18 zero-inflated models",
                   tolerance = 0.0005, key = "key")
  expect_reference(side(compared$errors, "actual"), side(compared$errors, "expected"),
                   reference = mplus_families,
                   covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = "observed-information standard errors, case 18 zero-inflated models",
                   tolerance = 0.0005, key = "key")
  # Proportions printed to five decimals: one unit of the last. Half a unit
  # is the rounding of the printed value alone; the other half is for where
  # the two searches stop. The ZINB trajectories' class logit (0.1158, error
  # 0.389) moves a proportion by 2.5e-6 for each 1e-5 of it, and latents'
  # 0.4710874 (GitHub's Ubuntu) is 2.4e-6 past the boundary of the printed
  # 0.47108, with the log likelihoods equal to the three decimals printed
  # (-3968.946).
  expect_reference(side(compared$proportions, "actual"), side(compared$proportions, "expected"),
                   reference = mplus_families, covers = "mixture_regression()",
                   quantity = "model-estimated class proportions, case 18 zero-inflated models",
                   tolerance = 0.00001, key = "key")
  expect_reference(side(compared$logits, "actual"), side(compared$logits, "expected"),
                   reference = mplus_families, covers = c("mixture_regression()", "coef.latents_mixture_regression()"),
                   quantity = "class logits [c#j], case 18 zero-inflated models", tolerance = 0.0005, key = "key")
  expect_reference(side(compared$logits, "actual_se"), side(compared$logits, "expected_se"),
                   reference = mplus_families, covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = "class logit standard errors (delta method), case 18 zero-inflated models",
                   tolerance = 0.0005, key = "key")
})
