# Known classes in mixture_regression() and its growth mixtures
# (`known_class`, R/known-class-regression.R).

skip_on_cran()

known_growth_data <- function(n = 240L, seed = 21L, levels = c("a", "b")) {
  withr::with_seed(seed, {
    g <- sample(levels, n, replace = TRUE, prob = c(0.45, 0.55))
    k <- ifelse(stats::runif(n) < ifelse(g == levels[[1L]], 0.7, 0.3), 1L, 2L)
    long <- expand.grid(time = 0:3, id = seq_len(n))
    long$g <- g[long$id]
    long$x <- stats::rnorm(n)[long$id]
    shift <- ifelse(long$g == levels[[1L]], 0, 0.6)
    person <- stats::rnorm(n, sd = 0.5)[long$id]
    long$y <- c(0, 3)[k[long$id]] + shift + person + c(1, -0.5)[k[long$id]] * long$time +
      stats::rnorm(nrow(long), sd = 0.8)
    long[c("id", "time", "g", "x", "y")]
  })
}

known_fit <- function(data, ..., n_starts = 4L) {
  mixture_regression(y ~ time, data, n_classes = 2, id = "id", class_level = "group",
                     known_class = "g", n_starts = n_starts, seed = 1, tol = 1e-10, ...)
}

known_term <- function(values) {
  counts <- as.vector(table(values))
  sum(counts * log(counts / sum(counts)))
}

# The log likelihood from its definition and the fit's own tables:
# sum_i log P(h_i) + log sum_k P(k | h_i) prod_t N(y_it; b0_hk + b1_hk t, s_hk^2).
known_growth_likelihood <- function(fit, data) {
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  classes <- as.data.frame(get_results(fit, "classes"))
  known <- as.data.frame(get_results(fit, "known_classes"))
  persons <- split(data, data$id)
  sum(vapply(persons, function(person) {
    h <- person$g[[1L]]
    densities <- vapply(c("class_1", "class_2"), function(k) {
      b <- coefficients[coefficients$known_class == h & coefficients$class == k, ]
      mean <- b$estimate[b$term == "(Intercept)"] + b$estimate[b$term == "time"] * person$time
      sigma <- classes$sigma[classes$known_class == h & classes$class == k]
      share <- classes$prior[classes$known_class == h & classes$class == k]
      share * prod(stats::dnorm(person$y, mean, sigma))
    }, numeric(1))
    log(known$proportion[known$known_class == h]) + log(sum(densities))
  }, numeric(1)))
}

test_that("each invariance level's log likelihood is its definition, and the levels nest", {
  data <- known_growth_data()
  levels <- c("full", "measurement", "variances", "none")
  fits <- lapply(stats::setNames(levels, levels), function(level) known_fit(data, invariance = level))
  likelihood <- vapply(fits, logLik, numeric(1))
  parameters <- vapply(fits, function(fit) attr(logLik(fit), "df"), numeric(1))
  expect_equal(unname(parameters), c(8, 9, 13, 15))
  expect_true(all(diff(likelihood) > -1e-6))
  vapply(levels, function(level) {
    expect_equal(known_growth_likelihood(fits[[level]], data), likelihood[[level]],
                 tolerance = 1e-8)
    TRUE
  }, logical(1))
})

test_that("full invariance is the plain fit plus the known classes' multinomial term", {
  data <- known_growth_data()
  joint <- known_fit(data, invariance = "full")
  plain <- mixture_regression(y ~ time, data, n_classes = 2, id = "id", class_level = "group",
                              n_starts = 4, seed = 1, tol = 1e-10)
  expect_equal(as.numeric(logLik(joint)),
               as.numeric(logLik(plain)) + known_term(unique(data[c("id", "g")])$g),
               tolerance = 1e-8)
  expect_equal(attr(logLik(joint), "df"), attr(logLik(plain), "df") + 1)
})

test_that("no invariance is a separate fit in every known class", {
  data <- known_growth_data()
  joint <- known_fit(data, invariance = "none")
  separate <- vapply(split(data, data$g), function(part) {
    as.numeric(logLik(mixture_regression(y ~ time, part, n_classes = 2, id = "id",
                                         class_level = "group", n_starts = 4, seed = 1,
                                         tol = 1e-10)))
  }, numeric(1))
  expect_equal(as.numeric(logLik(joint)),
               sum(separate) + known_term(unique(data[c("id", "g")])$g), tolerance = 1e-8)
})

test_that("relabelling the known classes moves the estimates with them", {
  data <- known_growth_data()
  renamed <- data
  renamed$g <- c(a = "zeta", b = "alpha")[data$g]
  original <- known_fit(data, invariance = "variances")
  relabelled <- known_fit(renamed, invariance = "variances")
  expect_equal(as.numeric(logLik(relabelled)), as.numeric(logLik(original)), tolerance = 1e-8)
  shares <- function(fit) {
    table <- as.data.frame(get_results(fit, "classes"))
    sort(table$share)
  }
  expect_equal(shares(relabelled), shares(original), tolerance = 1e-6)
  known <- as.data.frame(get_results(relabelled, "known_classes"))
  expect_setequal(known$known_class, c("alpha", "zeta"))
  expect_equal(sum(known$proportion), 1)
  expect_equal(known$n_persons, as.vector(table(unique(renamed[c("id", "g")])$g)))
})

test_that("the class shares of every known class sum to one", {
  fit <- known_fit(known_growth_data(), invariance = "measurement")
  classes <- as.data.frame(get_results(fit, "classes"))
  expect_equal(as.vector(tapply(classes$prior, classes$known_class, sum)), c(1, 1))
  expect_equal(as.vector(tapply(classes$share, classes$known_class, sum)), c(1, 1))
})

test_that("a view's standard errors are the joint covariance carried by the delta map", {
  data <- known_growth_data()
  fit <- known_fit(data, invariance = "measurement")
  membership <- as.data.frame(get_results(fit, "membership"))
  joint <- vcov(fit$estimation[[1L]])
  # Known class b's logit is the intercept plus b's indicator: its variance
  # is the sum of theirs and twice their covariance.
  names <- rownames(joint)
  intercept <- grep("membership.*class_2.*\\(Intercept\\)", names, value = TRUE)
  indicator <- grep("membership.*class_2.*\\.known_2", names, value = TRUE)
  expect_length(intercept, 1L)
  expect_length(indicator, 1L)
  expected <- sqrt(joint[intercept, intercept] + joint[indicator, indicator] +
                     2 * joint[intercept, indicator])
  expect_equal(membership$std_error[membership$known_class == "b"], expected, tolerance = 1e-8)
  expect_equal(membership$std_error[membership$known_class == "a"],
               sqrt(joint[intercept, intercept]), tolerance = 1e-8)
})

test_that("the analytic scores of the crossed model are the gradient of its log likelihood", {
  skip_if_not_installed("numDeriv")
  data <- known_growth_data(n = 80L)
  # Without random effects: the mixture regression engine.
  fit <- known_fit(data, invariance = "variances", vcov_type = "none")$estimation[[1L]]
  expect_true(any(grepl("^\\.known_2", colnames(fit$spec$w))))
  estimate <- .mixture_pack(fit$spec, fit$params)
  theta <- estimate + withr::with_seed(1, stats::rnorm(length(estimate), sd = 0.05))
  params <- .mixture_unpack(fit$spec, theta, fit$params)
  value <- function(t) {
    .mixture_expectation(fit$spec, .mixture_unpack(fit$spec, t, fit$params))$log_likelihood
  }
  analytic <- colSums(.mixture_unit_scores(fit$spec, params,
                                           .mixture_expectation(fit$spec, params)))
  expect_equal(unname(analytic), numDeriv::grad(value, theta), tolerance = 1e-6)
  # With a random intercept: the growth engine.
  growth <- known_fit(data, invariance = "variances", random = ~1, vcov_type = "none",
                      n_starts = 2L)$estimation[[1L]]
  view <- .growth_standard_view(growth)
  theta <- .growth_pack(view$spec, view$params) + 0.05
  value <- function(v) {
    .growth_expectation(view$spec, view$stats,
                        .growth_unpack(view$spec, v, view$params))$log_likelihood
  }
  scores <- colSums(.growth_scores(view$spec, view$stats,
                                   .growth_unpack(view$spec, theta, view$params)))
  expect_equal(unname(scores), numDeriv::grad(value, theta), tolerance = 1e-6)
})

test_that("every table carries the known class and plot draws one panel per known class", {
  data <- known_growth_data()
  fit <- mixture_regression(y ~ time, data, n_classes = 2, id = "id", class_level = "group",
                            random = ~1, known_class = "g", invariance = "variances",
                            n_starts = 3, seed = 1)
  tables <- get_results(fit, "all")
  expect_true(all(c("fit", "known_classes", "coefficients", "trajectories", "starts") %in%
                    names(tables)))
  per_known <- setdiff(names(tables), c("fit", "known_classes", "starts"))
  vapply(per_known, function(name) {
    expect_true("known_class" %in% names(as.data.frame(tables[[name]])), info = name)
    TRUE
  }, logical(1))
  groups <- as.data.frame(get_results(fit, "random_effects"))
  expect_equal(nrow(groups), length(unique(data$id)))
  expect_identical(groups$known_class, unique(data[c("id", "g")])$g[match(groups$id,
                                                                     unique(data$id))])
  expect_output(print(fit), "known classes of `g`")
  expect_output(print(summary(fit)), "Known class")
  plot <- plot(fit)
  expect_s3_class(plot, "ggplot")
  expect_true("known_class" %in% names(plot$data))
  expect_identical(as.data.frame(fit), get_results(fit, "coefficients"))
  expect_equal(nobs(fit), length(unique(data$id)))
})

test_that("known classes are refused where they are not defined", {
  data <- known_growth_data(n = 60L)
  varying <- data
  varying$g[[2L]] <- setdiff(c("a", "b"), varying$g[[1L]])
  expect_error(known_fit(varying), class = "latents_bad_data")
  few <- data
  few$g <- ifelse(few$id == 1L, "a", "b")
  expect_error(known_fit(few), class = "latents_bad_data")
  expect_error(known_fit(data, n_starts = 1L, invariance = "sometimes"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, known_class = "g"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                                  known_class = "g"),
               class = "latents_bad_argument")
  expect_error(known_fit(data, weights = rep(1, nrow(data))), class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time + g, data, n_classes = 2, id = "id",
                                  class_level = "group", known_class = "g"),
               class = "latents_bad_data")
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                                  class_level = "group", invariance = "none"),
               class = "latents_bad_argument")
})

test_that("coef() and vcov() give the fitted model's estimates, known logits aside", {
  data <- known_growth_data(n = 160L)
  measurement <- known_fit(data, n_starts = 2L)
  none <- known_fit(data, invariance = "none", n_starts = 2L)
  n_known <- length(unique(data$g))
  # The parameter count is the estimates plus the known classes' H - 1 logits.
  expect_identical(length(coef(measurement)) + n_known - 1L, as.integer(measurement$n_parameters))
  expect_identical(length(coef(none)) + n_known - 1L, as.integer(none$n_parameters))
  expect_identical(rownames(vcov(measurement)), names(coef(measurement)))
  prefixes <- sub("\\..*$", "", names(coef(none)))
  expect_identical(unique(prefixes), c("known_a", "known_b"))
  # Separate fits are independent: no covariance across known classes.
  covariance <- vcov(none)
  across <- outer(startsWith(rownames(covariance), "known_a."),
                  startsWith(colnames(covariance), "known_b."))
  expect_true(all(covariance[across > 0] == 0))
  expect_equal(unname(diag(covariance)),
               unname(c(diag(vcov(none$estimation[[1L]])), diag(vcov(none$estimation[[2L]])))))
})

test_that("a known-class summary is read with get_results()", {
  fit <- known_fit(known_growth_data(n = 160L), n_starts = 2L)
  summary_fit <- summary(fit)
  expect_identical(get_results(summary_fit, "known_classes"),
                   get_results(fit, "known_classes"))
  expect_identical(as.data.frame(summary_fit), summary_fit$coefficients)
})

test_that("known-class mixtures are compared on criteria and across invariance levels", {
  data <- known_growth_data(n = 160L)
  full <- known_fit(data, invariance = "full", n_starts = 2L)
  measurement <- known_fit(data, n_starts = 2L)
  table <- compare_models(full, measurement, test = "lrt")
  expect_s3_class(table, "latents_comparison")
  rows <- as.data.frame(table)
  expect_identical(rows$invariance, c("full", "measurement"))
  expect_equal(rows$lr_statistic[2L], 2 * (measurement$log_likelihood - full$log_likelihood))
  expect_identical(rows$lr_df[2L], as.integer(measurement$n_parameters - full$n_parameters))
  expect_equal(sum(rows$bic_weight), 1)
  expect_error(compare_models(measurement, full, test = "lrt"), class = "latents_bad_nesting")
  plain <- mixture_regression(y ~ time, data, 2, id = "id", class_level = "group",
                              n_starts = 2, seed = 1)
  expect_error(compare_models(full, plain), class = "latents_bad_argument")
  other <- known_fit(known_growth_data(n = 160L, seed = 5L), n_starts = 2L)
  expect_error(compare_models(full, other), class = "latents_incomparable_models")
})
